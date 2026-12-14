//-------------------------------------------------------------------
// ipm_optima_routes.cpp
//
// Route checks of the Optima path that do not need Optima itself:
// the early probe for systems with copied solid solutions, and the choice
// of the phase to seed after a stalled cold solve.
//
// This file is part of the GEMS3K code for thermodynamic modelling
// by Gibbs energy minimization. See http://gems.web.psi.ch
//-------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <vector>
#include "ms_multi.h"

extern thread_local bool g_tpdStrongSearch;   // defined in ipm_main.cpp
extern thread_local bool g_tpdTrialThrew;     // defined in ipm_main.cpp

namespace {

// a non-ideal solid solution: only such a phase can have a miscibility gap
bool nonIdealSolidSolution( const MULTI& pm, long int k )
{
    return k < pm.FIs && pm.L1[k] > 1 && ( pm.PHC[k] == PH_SINCOND || pm.PHC[k] == PH_SINDIS )
           && pm.sMod[k][SPHAS_TYP] != SM_IDEAL;
}

// the end-members of phase b match those of phase a one to one (same formulas); map[q] is b's end-member for a's q
bool sameEndMembers( const MULTI& pm, const std::vector<long int>& start, long int a, long int b, std::vector<long int>* map )
{
    if( pm.L1[a] != pm.L1[b] )
        return false;
    std::vector<long int> m( (size_t)pm.L1[a], -1 );
    std::vector<char> used( (size_t)pm.L1[b], 0 );
    for( long int q = 0; q < pm.L1[a]; q++ )
    {
        for( long int r = 0; r < pm.L1[b]; r++ )
            if( !used[(size_t)r] && std::equal( pm.A + ( start[(size_t)a] + q ) * pm.N, pm.A + ( start[(size_t)a] + q + 1 ) * pm.N,
                                                pm.A + ( start[(size_t)b] + r ) * pm.N ) )
            { m[(size_t)q] = r; used[(size_t)r] = 1; break; }
        if( m[(size_t)q] < 0 )
            return false;
    }
    if( map )
        *map = m;
    return true;
}

std::vector<long int> phaseStarts( const MULTI& pm )
{
    std::vector<long int> start( (size_t)pm.FI + 1, 0 );
    for( long int k = 0; k < pm.FI; k++ )
        start[(size_t)k + 1] = start[(size_t)k] + pm.L1[k];
    return start;
}

} // namespace

// The probe step for a cold call in a system without an aqueous phase that has two non-ideal solid solutions with the same
// end-members (a miscibility gap modelled by copies); 0 otherwise. In an aqueous system the check at an early step is not
// reliable, so the probe is not used there.
long int optima_twinprobe_at( const MULTI& pm, const BASE_PARAM* pa, bool warmLeg, bool referenceMode )
{
    if( pa->OptimaTwinProbe <= 0 || warmLeg || referenceMode )
        return 0;
    for( long int k = 0; k < pm.FIs; k++ )
        if( pm.PHC[k] == PH_AQUEL )
            return 0;
    const std::vector<long int> start = phaseStarts( pm );
    for( long int a = 0; a < pm.FIs; a++ )
    {
        if( !nonIdealSolidSolution( pm, a ) )
            continue;
        for( long int b = a + 1; b < pm.FIs; b++ )
            if( nonIdealSolidSolution( pm, b ) && sameEndMembers( pm, start, a, b, nullptr ) )
                return pa->OptimaTwinProbe;
    }
    return 0;
}

#ifdef USE_OPTIMA_SOLVER   // the class method below is declared only in Optima builds

// The amounts x and duals ye of the stalled solve are put into pm. Each non-ideal solid solution that holds almost nothing,
// or whose content can move to an empty copy, gets the wide phase stability search. The one with the most negative result
// below -1e-3 is seeded at its search composition with a tenth of the solids' amount. trial is the new start.
long int TMultiBase::OptimaStallReseedPick( const double* x, const double* ye, const double* xlo, const double* xhi,
                                            std::vector<double>& trial, long int& moveTo, double& tpd, double& amount )
{
    const long int L = pm.L;
    for( long int j = 0; j < L; j++ ) { pm.Y[j] = x[j]; pm.X[j] = x[j]; }
    for( long int i = 0; i < pm.N; i++ ) pm.U[i] = -ye[i];
    TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
    CalculateActivityCoefficients( LINK_UX_MODE );
    CalculateConcentrations( pm.X, pm.XF, pm.XFA );
    const std::vector<long int> start = phaseStarts( pm );
    double total = 0., solids = 0.;
    for( long int k = 0; k < pm.FI; k++ )
        for( long int j = start[(size_t)k]; j < start[(size_t)k + 1]; j++ )
        {
            total += std::max( x[j], 0. );
            if( pm.PHC[k] == PH_SINCOND || pm.PHC[k] == PH_SINDIS ) solids += std::max( x[j], 0. );
        }
    auto nearlyEmpty = [&]( long int k ) { return pm.XF[k] < 1e-9 * total; };
    long int best = -1;
    std::vector<double> bestY; std::vector<long int> bestMap;
    moveTo = -1; tpd = -1e-3; amount = 0.;
    const bool strongWas = g_tpdStrongSearch;
    g_tpdStrongSearch = true;   // the other side of a gap needs the search over the whole composition range
    for( long int k = 0; k < pm.FIs; k++ )
    {
        if( !nonIdealSolidSolution( pm, k ) )
            continue;
        // a phase whose members are all held by their bounds (switched off) cannot be seeded, nor receive a transfer
        auto movable = [&]( long int ph ) {
            for( long int j = start[(size_t)ph]; j < start[(size_t)ph+1]; j++ ) if( xhi[j] > xlo[j] ) return true;
            return false; };
        if( !movable( k ) )
            continue;
        std::vector<long int> map; long int to = -1;
        if( !nearlyEmpty( k ) )
        {
            for( long int b = 0; b < pm.FIs && to < 0; b++ )
                if( b != k && nonIdealSolidSolution( pm, b ) && nearlyEmpty( b ) && movable( b ) && sameEndMembers( pm, start, k, b, &map ) )
                    to = b;
            if( to < 0 )
                continue;
        }
        std::vector<double> yb;
        const double t = NativeTpdPhase( k, start[(size_t)k], yb );
        if( !g_tpdTrialThrew && t < tpd ) { tpd = t; best = k; moveTo = to; bestY = yb; bestMap = map; }
    }
    g_tpdStrongSearch = strongWas;
    if( best < 0 || !( solids > 0. ) )
    {
        moveTo = -1;
        return -1;
    }
    amount = 0.1 * solids;
    trial.assign( x, x + L );
    const long int bs = start[(size_t)best];
    for( long int q = 0; q < pm.L1[best]; q++ )
    {
        if( moveTo >= 0 )
        {
            const long int jt = start[(size_t)moveTo] + bestMap[(size_t)q];
            trial[(size_t)jt] = std::min( trial[(size_t)jt] + trial[(size_t)( bs + q )], xhi[jt] );
        }
        trial[(size_t)( bs + q )] = std::min( std::max( amount * bestY[(size_t)q], xlo[bs + q] ), xhi[bs + q] );
    }
    return best;
}

#endif   // USE_OPTIMA_SOLVER
