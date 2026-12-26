//-------------------------------------------------------------------
// $Id: s_fgl4.cpp 724 2012-10-02 14:25:25Z kulik $
//
/// \file s_solmod5.cpp
/// Implementation of TSolMod derived classes for specific ion interaction
///  aqueous activity models (TSIT, TPitzer, TEUNIQUAC)
//
// Copyright (c) 2008-2012  F.Hingerl, T.Wagner, D.Kulik
// <GEMS Development Team, mailto:gems2.support@psi.ch>
//
// This file is part of the GEMS3K code for thermodynamic modelling
// by Gibbs energy minimization <http://gems.web.psi.ch/GEMS3K/>
//
// GEMS3K is free software: you can redistribute it and/or modify
// it under the terms of the GNU Lesser General Public License as
// published by the Free Software Foundation, either version 3 of
// the License, or (at your option) any later version.

// GEMS3K is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU Lesser General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with GEMS3K code. If not, see <http://www.gnu.org/licenses/>.
//-------------------------------------------------------------------
//

#include <algorithm>
#include <fstream>
#include <map>
#include <type_traits>
#include <cstdlib>
using namespace std;
//#include "verror.h"
#include "s_solmod.h"
#include "jsonconfig.h"
#include "v_detail.h"

//=============================================================================================
// SIT model (NEA version) reimplementation for aqueous electrolyte solutions
// References:
// (c) DK/TW June 2009
//=============================================================================================


// Generic constructor for the TSIT class
TSIT::TSIT( SolutionData *sd, double *arM, double *arZ, double *dW, double *eW ):
                TSolMod( sd )
{
    alloc_internal();
    z = arZ;
    m = arM;
    RhoW = dW;
    EpsW = eW;
}


TSIT::~TSIT()
{
    free_internal();
}


void TSIT::alloc_internal()
{
    LnG = new double [NComp];
    dLnGdT = new double [NComp];
    d2LnGdT2 = new double [NComp];
    dLnGdP = new double [NComp];
    E0 = new double *[NComp];
    E1 = new double *[NComp];
    dE0 = new double *[NComp];
    dE1 = new double *[NComp];
    d2E0 = new double *[NComp];
    d2E1 = new double *[NComp];

    for (long int j=0; j<NComp; j++)
    {
        // zeroed once here; PTparam() sets only the listed pairs, the same ones on every call
        E0[j] = new double [NComp]();
        E1[j] = new double [NComp]();
        dE0[j] = new double [NComp]();
        dE1[j] = new double [NComp]();
        d2E0[j] = new double [NComp]();
        d2E1[j] = new double [NComp]();
    }
}


void TSIT::free_internal()
{
    for (long int j=0; j<NComp; j++)
    {
        delete[]E0[j];
        delete[]E1[j];
        delete[]dE0[j];
        delete[]dE1[j];
        delete[]d2E0[j];
        delete[]d2E1[j];
    }
    delete[]LnG;
    delete[]dLnGdT;
    delete[]d2LnGdT2;
    delete[]dLnGdP;
    delete[]E0;
    delete[]E1;
    delete[]dE0;
    delete[]dE1;
    delete[]d2E0;
    delete[]d2E1;
}


long int TSIT::PTparam()
{
    long int ip, i1, i2;
    double p0, p1, alp, bet, dal, rho, eps, dedt, d2edt2, dedp;

    // read and convert interaction parameters that have non-standard value (all other entries stay 0 from alloc_internal)
    for (ip=0; ip<NPar; ip++)
    {
        i1 = aIPx[MaxOrd*ip];
        i2 = aIPx[MaxOrd*ip+1];
        p0 = aIPc[NPcoef*ip];
        p1 = NPcoef > 1 ? aIPc[NPcoef*ip+1] : 0.;  // a table with one coefficient has no log10(I) term
        E0[i1][i2] = p0;
        E1[i1][i2] = p1;
        E0[i2][i1] = p0;
        E1[i2][i1] = p1;
    }

    // read and convert rho and eps
    rho = RhoW[0];
    alp = - 1./rho*RhoW[1];
    dal = pow(alp,2.) - 1./rho*RhoW[2];
    bet = 1./rho*RhoW[3];
    eps = EpsW[0];
    dedt = 1./eps*EpsW[1];
    d2edt2 = - 1./pow(eps,2.)*pow(EpsW[1],2.) + 1./eps*EpsW[2];
    dedp = 1./eps*EpsW[3];

    // calculate A term of Debye-Huckel equation (and derivatives)
    A = (1.82483e6)*sqrt(rho) / pow(Tk*eps,1.5);
    dAdT = - 3./2.*A*( dedt + 1./Tk + alp/3. );
    d2AdT2 = 1./A*pow(dAdT,2.) - 3./2.*A*( d2edt2 - 1/pow(Tk,2.) + 1/3.*dal );
    dAdP = 1./2.*A*( bet - 3.*dedp);

    ErrorIf( fabs(A) < 1e-9, "SIT model",
            "Error: DH parameter A was not calculated - no values of RhoW and EpsW !" );

    return 0;
}


/// Calculates activity coefficients in SIT (NEA) model
long int TSIT::MixMod()
{
    long int j, i1, i2, ip;
    double sqI=0.0, lgI=0.0, Z2, lgGam, SumSIT, lg_to_ln;
    lg_to_ln = GEMS3K_LN10;

    I = IonicStrength();
    // this check was already performed in CalculateActivityCoefficients()
    if( I < 1e-6 )
    {
        for( j=0; j<NComp; j++)
            lnGamma[j] = 0.;
        return 0;
    }
    sqI = sqrt(I);
    lgI = log10(I);

    // SIT sums of all species in one pass over the parameters, added in the same order as per species
    // Corrected to 2-coeff SIT parameter and extended to neutral species by DK on 13.05.2009
    std::vector<double> sumSIT( NComp, 0. );
    for( ip=0; ip<NPar; ip++ )
    {
        i1 = aIPx[ip*MaxOrd];  // order of indexes for binary parameters plays no role
        i2 = aIPx[ip*MaxOrd+1];

        if( i1 == i2 )
        {   // a neutral species with itself (eps = 2 lambda(n,n) / ln 10): eps m in lgGamma, as the sum of NEA Eq. B.1
            if( flagSelf == 1 && i1 != NComp-1 && !noZero( z[i1] ) )
                sumSIT[i1] += ( E0[i1][i1] + E1[i1][i1]*lgI ) * m[i1];
            continue;
        }

        sumSIT[i1] += ( E0[i1][i2] + E1[i1][i2]*lgI ) * m[i2];  // epsilon
        sumSIT[i2] += ( E0[i1][i2] + E1[i1][i2]*lgI ) * m[i1];  // epsilon
    }

    // loop over species
    for( j=0; j<NComp; j++ )
    {
        lgGam = 0.;

        SumSIT = 0.;
        if( j != NComp-1 )  // not for water solvent
            SumSIT = sumSIT[j];

        // Charged species
        if( noZero(z[j]) )
        {
            lgGam = 0.;
            Z2 = z[j]*z[j];
            lgGam = ( - A * sqI * Z2 ) / ( 1. + 1.5 * sqI );  // DH part for charged species
            lgGam += SumSIT;
            lnGamma[j] = lgGam * lg_to_ln;
        }

        else // neutral species and water solvent
        {
            // neutral species
            if ( j != (NComp-1) )
            {
                lgGam = 0.;
                Z2 = 0.;
                lgGam += SumSIT;
                lnGamma[j] = lgGam * lg_to_ln;
            }

            // water solvent: activity from the SIT osmotic coefficient (NEA TDB), or ideal (flagH2O = 0)
            else
            {
                lgGam = 0.;
                lnGamma[j] = lgGam * lg_to_ln;
                if( flagH2O == 1 )
                {
                    const double Nw = 1000./MwH2O;
                    double mt = 0., pairs = 0.;
                    for( long int k = 0; k < NComp-1; k++ )
                        mt += m[k];
                    for( long int q = 0; q < NPar; q++ )
                    {
                        const long int a1 = aIPx[q*MaxOrd], a2 = aIPx[q*MaxOrd+1];
                        if( a1 == NComp-1 || a2 == NComp-1 )
                            continue;
                        if( a1 == a2 && !( flagSelf == 1 && !noZero( z[a1] ) ) )
                            continue;   // a self pair counts only for a neutral species
                        pairs += ( a1 == a2 ? 0.5 : 1. ) * ( E0[a1][a2] + E1[a1][a2]*lgI ) * m[a1] * m[a2];   // self pair: eps m^2 / 2
                    }
                    const double y = 1.5 * sqI;
                    const double lgaw = ( 1. / Nw ) * ( - mt / lg_to_ln
                        + 2. * A / ( 1.5*1.5*1.5 ) * ( 1. + y - 1. / ( 1. + y ) - 2. * log( 1. + y ) ) - pairs );
                    lnGamma[j] = lgaw * lg_to_ln - log( x[j] );   // mole-fraction scale
                }
            }
        }
    } // j

    return 0;
}


long int TSIT::ExcessProp( double *Zex )
{
    long int j, i1, i2, ip;
    double sqI=0.0, lgI=0.0, Z2, SumSIT, lg_to_ln, g, dgt, d2gt, dgp;
    lg_to_ln = GEMS3K_LN10;
    g = 0.; dgt = 0.; d2gt = 0.; dgp = 0.;

    I = IonicStrength();
    // this check was already performed in CalculateActivityCoefficients()
    if( I < 1e-6 )
    {
        for( j=0; j<NComp; j++)
        {
            LnG[j] = 0.;
            dLnGdT[j] = 0.;
            d2LnGdT2[j] = 0.;
            dLnGdP[j] = 0.;
        }
        Zex[0] = Gex = 0.0;
        Zex[1] = Hex = 0.0;
        Zex[2] = Sex = 0.0;
        Zex[3] = CPex = 0.0;
        Zex[4] = Vex = 0.0;
        Zex[5] = Aex = 0.0;
        Zex[6] = Uex = 0.0;
        return 0;
    }
    sqI = sqrt(I);
    lgI = log10(I);

    // loop over species
    for( j=0; j<NComp; j++ )
    {
        // Calculation of the SIT sum (new variant)
        // Corrected to 2-coeff SIT parameter and extended to neutral species by DK on 13.05.2009
        SumSIT = 0.;
        if( j != NComp-1 )  // not for water solvent
        {
            for( ip=0; ip<NPar; ip++ )
            {
                i1 = aIPx[ip*MaxOrd];  // order of indexes for binary parameters plays no role
                i2 = aIPx[ip*MaxOrd+1];

                if( i1 == i2 )
                {   // a neutral species with itself, as in MixMod() (pa_SitNeutralSelf)
                    if( flagSelf == 1 && i1 == j && !noZero( z[j] ) )
                        SumSIT += ( E0[i1][i1] + E1[i1][i1]*lgI ) * m[i1];
                    continue;
                }

                if( i1 == j )
                {
                    // SumSIT += ( aIPc[ip*NPcoef] + aIPc[ip*NPcoef+1]*lgI ) * m[index2]; // epsilon
                    SumSIT += ( E0[i1][i2] + E1[i1][i2]*lgI ) * m[i2]; // epsilon
                }

                else if( i2 == j )
                {
                    // SumSIT += ( aIPc[ip*NPcoef] + aIPc[ip*NPcoef+1]*lgI ) * m[index1]; // epsilon
                    SumSIT += ( E0[i1][i2] + E1[i1][i2]*lgI ) * m[i1]; // epsilon
                }
            }
        }

        // Charged species (no TP dependence of SIT parameters)
        if( noZero(z[j]) )
        {
            Z2 = z[j]*z[j];
            LnG[j] = ( - ( A * sqI * Z2 ) / ( 1. + 1.5 * sqI ) + SumSIT ) * lg_to_ln;   // as in MixMod()
            dLnGdT[j] = - ( ( dAdT * sqI * Z2 ) / ( 1. + 1.5 * sqI ) ) * lg_to_ln;
            d2LnGdT2[j] = - ( ( d2AdT2 * sqI * Z2 ) / ( 1. + 1.5 * sqI ) ) * lg_to_ln;
            dLnGdP[j] = - ( ( dAdP * sqI * Z2 ) / ( 1. + 1.5 * sqI ) ) * lg_to_ln;
        }

        // neutral species and water solvent
        else
        {
            // neutral species
            if ( j != (NComp-1) )
            {
                LnG[j] = ( SumSIT ) * lg_to_ln;
                dLnGdT[j] = 0.;
                d2LnGdT2[j] = 0.;
                dLnGdP[j] = 0.;
            }

            // water solvent: the SIT osmotic coefficient as in MixMod() (pa_SitWaterActivity), or ideal water
            else
            {
                LnG[j] = 0.;
                dLnGdT[j] = 0.;
                d2LnGdT2[j] = 0.;
                dLnGdP[j] = 0.;
                if( flagH2O == 1 )
                {
                    const double Nw = 1000./MwH2O;
                    double mt = 0., pairs = 0.;
                    for( long int k = 0; k < NComp-1; k++ )
                        mt += m[k];
                    for( long int q = 0; q < NPar; q++ )
                    {
                        const long int a1 = aIPx[q*MaxOrd], a2 = aIPx[q*MaxOrd+1];
                        if( a1 == NComp-1 || a2 == NComp-1 )
                            continue;
                        if( a1 == a2 && !( flagSelf == 1 && !noZero( z[a1] ) ) )
                            continue;
                        pairs += ( a1 == a2 ? 0.5 : 1. ) * ( E0[a1][a2] + E1[a1][a2]*lgI ) * m[a1] * m[a2];
                    }
                    const double y = 1.5 * sqI;
                    const double fy = 2. / ( 1.5*1.5*1.5 ) * ( 1. + y - 1. / ( 1. + y ) - 2. * log( 1. + y ) );
                    const double lgaw = ( 1. / Nw ) * ( - mt / lg_to_ln + A * fy - pairs );
                    LnG[j] = lgaw * lg_to_ln - log( x[j] );   // mole-fraction scale
                    // only A depends on T and P
                    dLnGdT[j] = ( 1. / Nw ) * dAdT * fy * lg_to_ln;
                    d2LnGdT2[j] = ( 1. / Nw ) * d2AdT2 * fy * lg_to_ln;
                    dLnGdP[j] = ( 1. / Nw ) * dAdP * fy * lg_to_ln;
                }
            }
        }

        g += x[j]*LnG[j];
        dgt += x[j]*dLnGdT[j];
        d2gt += x[j]*d2LnGdT2[j];
        dgp += x[j]*dLnGdP[j];

    } // j

    // increment thermodynamic properties
    Gex = (R_CONST*Tk) * g;
    Hex = - R_CONST*pow(Tk,2.) * dgt;
    // Sex = - R_CONST * ( g + Tk*dgt );
    Sex = (Hex-Gex)/Tk;
    CPex = - R_CONST * ( 2.*Tk*dgt + pow(Tk,2.)*d2gt );
    Vex = (R_CONST*Tk) * dgp;
    Aex = Gex - Vex*Pbar;
    Uex = Hex - Vex*Pbar;

    // assigments (excess properties)
    Zex[0] = Gex;
    Zex[1] = Hex;
    Zex[2] = Sex;
    Zex[3] = CPex;
    Zex[4] = Vex;
    Zex[5] = Aex;
    Zex[6] = Uex;

    return 0;
}


/// calculates ideal mixing properties
long int TSIT::IdealProp( double *Zid )
{
    long int j;
    double si;
    si = 0.0;
    for (j=0; j<NComp; j++)
    {
        if ( x[j] > 1.0e-32 )
            si += x[j]*log(x[j]);
    }
    Hid = 0.0;
    CPid = 0.0;
    Vid = 0.0;
    Sid = (-1.)*R_CONST*si;
    Gid = Hid - Sid*Tk;
    Aid = Gid - Vid*Pbar;
    Uid = Hid - Vid*Pbar;

    // assignments (ideal mixing properties)
    Zid[0] = Gid;
    Zid[1] = Hid;
    Zid[2] = Sid;
    Zid[3] = CPid;
    Zid[4] = Vid;
    Zid[5] = Aid;
    Zid[6] = Uid;

    return 0;
}


/// calculates true ionic strength
/// The same equations as MixMod(), written on the molalities only; ln a(H2O) = ln x(H2O) = -ln(1 + Mw * sum m).
template<class R> void TSIT::lnGammaFromMolalitiesT( const R* mm, R* out ) const
{
    const long int w = NComp - 1;
    const double lg_to_ln = GEMS3K_LN10;
    R is( 0. ), mt( 0. );
    for( long int j = 0; j < w; j++ )
    {
        is += 0.5 * z[j] * z[j] * mm[j];
        mt += mm[j];
    }
    for( long int j = 0; j < NComp; j++ )
        out[j] = R( 0. );
    out[w] = - log( 1. + (MwMolal/1000.) * mt );   // Mw of the molalities: the solver's x(H2O)
    if( is < 1e-6 )
        return;   // MixMod() gives zero there
    const R sqI = sqrt( is );
    const R lgI = log( is ) / lg_to_ln;
    std::vector<R> sumSIT( (size_t)NComp, R( 0. ) );
    for( long int ip = 0; ip < NPar; ip++ )
    {
        const long int i1 = aIPx[ip*MaxOrd];
        const long int i2 = aIPx[ip*MaxOrd+1];
        if( i1 == i2 )
        {   // a neutral species with itself (eps = 2 lambda(n,n) / ln 10): eps m in lgGamma
            if( flagSelf == 1 && i1 != w && !noZero( z[i1] ) )
                sumSIT[(size_t)i1] += ( E0[i1][i1] + E1[i1][i1] * lgI ) * mm[i1];
            continue;
        }
        const R eps = E0[i1][i2] + E1[i1][i2] * lgI;
        sumSIT[(size_t)i1] += eps * mm[i2];
        sumSIT[(size_t)i2] += eps * mm[i1];
    }
    for( long int j = 0; j < w; j++ )
    {
        R lgGam = sumSIT[(size_t)j];
        if( noZero( z[j] ) )
            lgGam += ( - A * z[j] * z[j] * sqI ) / ( 1. + 1.5 * sqI );
        out[j] = lgGam * lg_to_ln;
    }
    // ln a(H2O) from the SIT osmotic coefficient (NEA TDB), as in MixMod()
    if( flagH2O == 1 )
    {
        const double Nw = 1000./MwH2O;
        const R y = 1.5 * sqI;
        R pairs( 0. );
        for( long int ip = 0; ip < NPar; ip++ )
        {
            const long int i1 = aIPx[ip*MaxOrd], i2 = aIPx[ip*MaxOrd+1];
            if( i1 == w || i2 == w )
                continue;
            if( i1 == i2 && !( flagSelf == 1 && !noZero( z[i1] ) ) )
                continue;   // a self pair counts only for a neutral species
            pairs += ( i1 == i2 ? 0.5 : 1. ) * ( E0[i1][i2] + E1[i1][i2] * lgI ) * mm[i1] * mm[i2];   // self pair: eps m^2 / 2
        }
        const R lgaw = ( 1. / Nw ) * ( - mt / lg_to_ln
            + 2. * A / ( 1.5 * 1.5 * 1.5 ) * ( 1. + y - 1. / ( 1. + y ) - 2. * log( 1. + y ) ) - pairs );
        out[w] = lgaw * lg_to_ln;
    }
}

long int TSIT::MolalityDirectionalDerivatives( const std::vector<double>& D, long int nDir, std::vector<double>& Out )
{
    // on the ionic-strength cutoff (1e-6), a direction that lowers I enters the branch where the charged terms vanish:
    // the slope there is not the active branch's one, so the caller falls back to finite differences
    {
        const long int w = NComp - 1;
        double is = 0.;
        for( long int j = 0; j < w; j++ ) is += 0.5 * z[j] * z[j] * m[j];
        if( nDir > 0 && (long int)D.size() >= nDir*NComp && is >= 1e-6 && is <= 1e-6 * ( 1. + 1e-12 ) )
            for( long int k = 0; k < nDir; k++ )
            {
                double dI = 0.;
                for( long int j = 0; j < w; j++ ) dI += 0.5 * z[j] * z[j] * D[(size_t)( k*NComp + j )];
                if( dI < 0. ) return -2;
            }
    }
    return gems3k::molality_directional_derivatives( [this]( const auto* mm, auto* out ) { lnGammaFromMolalitiesT( mm, out ); },
                                                     m, NComp, D, nDir, Out );
}

long int TSIT::MolalitySecants( const std::vector<double>& D, const std::vector<double>& h, long int nDir,
                                std::vector<double>& Out )
{
    return gems3k::molality_secants( [this]( const auto* mm, auto* out ) { lnGammaFromMolalitiesT( mm, out ); },
                                     m, NComp, D, h, nDir, Out );
}


double TSIT::IonicStrength()
{
    double Is = 0.;

    for( long int ii=0; ii<(NComp-1); ii++ )
        Is += 0.5*( z[ii]*z[ii]*m[ii] );

    return Is;
}



//=============================================================================================
// Pitzer model for aqueous electrolyte solutions, Harvie-Moller-Weare (HMW) version
// References: Zhang et al. (2006)
// (c) FH/SD December 2008
//=============================================================================================


// Generic constructor for the TPitzer class
TPitzer::TPitzer( SolutionData *sd, double *arM, double *arZ, double *dW, double *eW ):
                TSolMod( sd )
{
    aZ = arZ;
    aM = arM;
    RhoW = dW;
    EpsW = eW;

    Aphi = dAphidT = d2AphidT2 = I = Is = Ffac = Zfac = 0.0;

    // calculate sizes Nc, Na, Nn, Ns
    calcSizes();

    // reallocate internal arrays and set zeros
    alloc_internal();
}


TPitzer::~TPitzer()
{
    free_internal();
}


void TPitzer::alloc_internal()
{
    long int i,j;
    long int ic, ia, in, ic1, ia1;

    // Input parameter arrays
    // 1D objects
    xcx = new long int[Nc];
    xax = new long int[Na];
    xnx = new long int[Nn];
    pmc = new double[Nc];
    pma = new double[Na];
    pmn = new double[Nn];
    zc = new double[Nc];
    za = new double[Na];

    //2D objects
    Bet0	= new double *[Nc];		// c,a
    Bet1	= new double *[Nc];		// c,a
    Bet2	= new double *[Nc];		// c,a
    Cphi	= new double *[Nc];		// c,a
    Alp1	= new double *[Nc];		// c,a
    Alp2	= new double *[Nc];		// c,a
    Theta	= new double *[Nc];		// c,c1
    Theta1	= new double *[Na];		// a,a1
    Lam		= new double *[Nn];	    // n,c
    Lam1	= new double *[Nn];		// n,a

    // coefficient[Nc][] allocations
    for(i=0; i<Nc ; i++)
    {
        // zero by default: the zeroing loop below runs only when the phase has a neutral species
        Bet0[i]   = new double[Na]();
        Bet1[i]   = new double[Na]();
        Bet2[i]   = new double[Na]();
        Cphi[i]   = new double[Na]();
        Alp1[i]   = new double[Na]();
        Alp2[i]   = new double[Na]();
        Theta[i]  = new double[Nc]();
    }

    // coefficient[Nn][] allocations
    for(i=0; i<Nn; i++)
    {
        Lam[i]   = new double[Nc];
        Lam1[i]  = new double[Na];
    }

    // coefficient[Na][] allocations
    for( i=0; i<Na ; i++)
    {
        Theta1[i] = new double[Na];
    }

    //3D objects
    Psi  = new double **[Nc];		// c,c1,a
    Psi1 = new double **[Na];		// a,a1,c
    Zeta = new double **[Nn];		// n,c,a
    Eta = new double **[Nc];		// c,c1,n
    Eta1= new double **[Na];		// a,a1,n

    //coefficient[Nc][Nc][Na] allocations
    for(i=0; i<Nc; i++)
    {
        Psi[i]   = new double *[Nc];
        for(j=0; j<Nc; j++)
        {
            Psi[i][j] = new double [Na];
        }
    }

    //coefficient[Na][Na][Nc] allocations
    for(i=0; i<Na; i++)
    {
        Psi1[i] = new double *[Na];
        for(j=0; j<Na; j++)
        {
            Psi1[i][j] = new double [Nc];
        }
    }

    //coefficient[Nn][Nc][Na] allocations
    for(i=0; i<Nn; i++)
    {
        Zeta[i]  = new double *[Nc];
        for(j=0; j<Nc; j++)
        {
            Zeta[i][j] = new double[Na];
        }
    }

    //coefficient[Nc][Nc1][Nn] allocations
    for(i=0; i<Nc; i++)
    {
        Eta[i]   = new double *[Nc];
        for(j=0; j<Nc; j++)
        {
            Eta[i][j] = new double [Nn];
        }
    }

    //coefficient[Na][Na1][Nn] allocations
    for(i=0; i<Na; i++)
    {
        Eta1[i] = new double *[Na];
        for(j=0; j<Na; j++)
        {
            Eta1[i][j] = new double [Nn];
        }
    }

    //MacInnes Parameter Array for binary KCl solution
    McI_PT_array = new double[13];

    //MacInnes Activity coefficient array
    long int alle = Ns + 1;
    GammaMcI = new double[alle];


    // initialize work objects with standard values

    for(ic=0; ic<Nc; ic++)
    {
        for(ic1=0; ic1<Nc; ic1++)
        {
            Theta[ic][ic1]	= 0.0;
            for(ia=0; ia<Na; ia++)
            {
                Psi[ic][ic1][ia] = 0.0;
            }
            for(in=0; in<Nn; in++)
            {
                Eta[ic][ic1][in] = 0.0;
            }
        }
    }

    for(ia=0; ia<Na; ia++)
    {
        for(ia1=0; ia1<Na; ia1++)
        {
            Theta1[ia][ia1]	= 0.0;
            for(ic=0; ic<Nc; ic++)
            {
                Psi1[ia][ia1][ic] = 0.0;
            }
            for(in=0; in<Nn; in++)
            {
                Eta1[ia][ia1][in] = 0.0;
            }
        }
    }

    Lam2.assign( (size_t)( Nn*Nn ), 0. );
    for(in=0; in<Nn; in++)
    {
        for(ic=0; ic<Nc; ic++)
        {
            Lam[in][ic] = 0.0;
            for(ia=0; ia<Na; ia++)
            {
                Bet0[ic][ia]     = 0.0;
                Bet1[ic][ia]     = 0.0;
                Bet2[ic][ia]     = 0.0;
                Cphi[ic][ia]     = 0.0;
                Alp1[ic][ia]     = 0.0;
                Alp2[ic][ia]     = 0.0;
                Lam1[in][ia]     = 0.0;
                Zeta[in][ic][ia] = 0.0;
            }
        }
    }

    for(ic=0; ic<13; ic++)
    {
        McI_PT_array[ic] = 0.0;
    }

    for(ic=0; ic<alle; ic++)
    {
        GammaMcI[ic] = 0.0;
    }
}


void TPitzer::free_internal()
{
    long int i, j;

    // delete internal work objects
    for(i=0; i<Nc ; i++)
    {
        delete[]Bet0[i];
        delete[]Bet1[i];
        delete[]Bet2[i];
        delete[]Cphi[i];
        delete[]Alp1[i];
        delete[]Alp2[i];
        delete[]Theta[i];
    }

    for( i=0; i<Na ; i++)
    {
        delete[]Theta1[i];
    }

    delete[]Bet0;
    delete[]Bet1;
    delete[]Bet2;
    delete[]Cphi;
    delete[]Alp1;
    delete[]Alp2;
    delete[]Theta;
    delete[]Theta1;

    for(i=0; i<Na; i++)
    {
        for(j=0; j<Na; j++)
        {
            delete[]Psi1[i][j];
            delete[]Eta1[i][j];
        }
    }
    for(i=0; i<Na; i++)
    {
        delete[]Psi1[i];
        delete[]Eta1[i];
    }
    delete[]Psi1;
    delete[]Eta1;

    for(i=0; i<Nc; i++)
    {
        for(j=0; j<Nc; j++)
        {
            delete[]Psi[i][j];
            delete[]Eta[i][j];
        }
    }
    for(i=0; i<Nc; i++)
    {
            delete[]Psi[i];
            delete[]Eta[i];
    }
    delete[]Psi;
    delete[]Eta;



    for(i=0; i<Nn; i++)
    {
        for(j=0; j<Nc; j++)
        {
            delete[]Zeta[i][j];
        }
    }

    for(i=0; i<Nn; i++)
    {
        delete[]Zeta[i];
    }
    delete[]Zeta;


    for( i=0; i<Nn ; i++)
    {
        delete[]Lam[i];
    }
    delete[]Lam;

    for( i=0; i<Nn ; i++)
    {
        delete[]Lam1[i];
    }
    delete[]Lam1;

    delete[]xcx;
    delete[]xax;
    delete[]xnx;
    delete[]pmc;
    delete[]pma;
    delete[]pmn;
    delete[]zc;
    delete[]za;
    delete[]McI_PT_array;
    delete[]GammaMcI;
}


/// Output of test results into text file (standalone variant only)
void TPitzer::Pitzer_test_out( const char *path, double Y )
{

//	long int ii, c, a, n;

    ofstream ff(GemsSettings::with_directory(path), ios::app );
    ErrorIf( !ff.good() , path, "Fileopen error");
    int number_after_decimalpoint = 4;
    ff.setf(ios::fixed);
    ff.setf(ios::showpoint);
    ff.setf(ios::showpos);
    ff.precision(number_after_decimalpoint);
    ff <<" "<<exp(lnGamma[0])<<" "<<exp(lnGamma[1])<<" "<<exp(lnGamma[2])<<" "<<exp(lnGamma[3])<<" "<<exp(lnGamma[4])<<" "<<Y<<endl;
    ff << endl;
}


long int TPitzer::PTparam( )
{
    // build conversion of species indexes between aqueous phase and Pitzer parameter tables
    setIndexes();

    // calculate vector of interaction parameters corrected to T,P of interest
    PTcalc( 0 );

    // GEMS3K_PITZER_CENSUS: write the number of nonzero interaction parameters per table to stderr
    if( std::getenv( "GEMS3K_PITZER_CENSUS" ) )
    {
        auto nz2 = [&]( double** t, long int n1, long int n2, bool upper ) {
            long int c = 0;
            for( long int i = 0; i < n1; i++ )
                for( long int j = upper ? i+1 : 0; j < n2; j++ )
                    if( t[i][j] != 0. ) c++;
            return c; };
        auto nz3 = [&]( double*** t, long int n1, long int n2, long int n3, bool upper ) {
            long int c = 0;
            for( long int i = 0; i < n1; i++ )
                for( long int j = upper ? i+1 : 0; j < n2; j++ )
                    for( long int k = 0; k < n3; k++ )
                        if( t[i][j][k] != 0. ) c++;
            return c; };
        fprintf( stderr, "PITZER_CENSUS Nc=%ld Na=%ld Nn=%ld Bet0=%ld/%ld Bet1=%ld Bet2=%ld Cphi=%ld Theta=%ld/%ld Theta1=%ld/%ld "
                 "Psi=%ld/%ld Psi1=%ld/%ld Lam=%ld/%ld Lam1=%ld/%ld Zeta=%ld/%ld Eta=%ld/%ld Eta1=%ld/%ld\n",
                 Nc, Na, Nn, nz2( Bet0, Nc, Na, false ), Nc*Na, nz2( Bet1, Nc, Na, false ), nz2( Bet2, Nc, Na, false ),
                 nz2( Cphi, Nc, Na, false ), nz2( Theta, Nc, Nc, true ), Nc*(Nc-1)/2, nz2( Theta1, Na, Na, true ), Na*(Na-1)/2,
                 nz3( Psi, Nc, Nc, Na, true ), Nc*(Nc-1)/2*Na, nz3( Psi1, Na, Na, Nc, true ), Na*(Na-1)/2*Nc,
                 nz2( Lam, Nn, Nc, false ), Nn*Nc, nz2( Lam1, Nn, Na, false ), Nn*Na,
                 nz3( Zeta, Nn, Nc, Na, false ), Nn*Nc*Na, nz3( Eta, Nc, Nc, Nn, true ), Nc*(Nc-1)/2*Nn,
                 nz3( Eta1, Na, Na, Nn, true ), Na*(Na-1)/2*Nn );
    }

    return 0;
}


long int TPitzer::MixMod()
{
    // Refreshing molalities of cations, anions, and neutral species
    // Added by DK on 01.Dec.2009
    long int ic, ia, in, iRet;

    for( ic=0; ic<Nc; ic++){
        pmc[ic] = aM[xcx[ic]];
        zc[ic] = aZ[xcx[ic]];
      }

    for(ia=0; ia<Na; ia++){
        pma[ia] = aM[xax[ia]];
        za[ia] = aZ[xax[ia]];
     }

    for(in=0; in<Nn; in++){   //Important bugfix (was in>Nn) 17/12/2012 SD
        pmn[in] = aM[xnx[in]];
    }

    iRet = Pitzer_calc_Gamma();
    return iRet;
}


/// calculates ideal mixing properties
long int TPitzer::IdealProp( double *Zid )
{
    long int j;
    double si;
    si = 0.0;
    for (j=0; j<NComp; j++)
    {
        if ( x[j] > 1.0e-32 )
            si += x[j]*log(x[j]);
    }
    Hid = 0.0;
    CPid = 0.0;
    Vid = 0.0;
    Sid = (-1.)*R_CONST*si;
    Gid = Hid - Sid*Tk;
    Aid = Gid - Vid*Pbar;
    Uid = Hid - Vid*Pbar;

    // assignments (ideal mixing properties)
    Zid[0] = Gid;
    Zid[1] = Hid;
    Zid[2] = Sid;
    Zid[3] = CPid;
    Zid[4] = Vid;
    Zid[5] = Aid;
    Zid[6] = Uid;

    return 0;
}


/// Calculation of activity coefficients
long int TPitzer::Pitzer_calc_Gamma( )
{
    State<double> st = dState();
    calcGammaT( st, lnGamma );
    lnGamma[Ns] -= log(x[Ns]);
    return 0;
}


/// calculation of activity coefficient of KCl
long int TPitzer::Pitzer_McInnes_KCl( )
{
    McInnes_KCl( );
    return 0;
}


/// Build conversion of species indexes.
/// list of indexes of Nc cations in aqueous phase
/// list of indexes of Na anions in aq phase
/// list of indexes of Nn neutral species in aq phase
void TPitzer::setIndexes()
{
    long int jj, ic, ia, in;

    ic = ia = in = 0;

    for( jj=0; jj<NComp-1; jj++ ) // -1 = no check H2O
    {
        if( aZ[jj] > 0 )
        {
            xcx[ic] = jj;
            ic++;
        }

        else
            if( aZ[jj] < 0 )
            {
                xax[ia] = jj;
                ia++;
            }
            else
            {
                xnx[in] = jj;
                in++;
            }
    }

    for( ic=0; ic<Nc; ic++){
    pmc[ic] = aM[xcx[ic]];
    zc[ic] = aZ[xcx[ic]];
    }

    for(ia=0; ia<Na; ia++){
    pma[ia] = aM[xax[ia]];
    za[ia] = aZ[xax[ia]];
    }

    for(in=0; in<Nn; in++){  //Important bugfix (was in>Nn) 16/06/2022 SD
    pmn[in] = aM[xnx[in]];
    }

}


/// Pitzer parameters at T of interest (5 term)
double TPitzer::G_ex_par5(long int ii)
{
    double Tr, G_ex_par;

    Tr = 298.15;
    G_ex_par = aIPc[ii * NPcoef + 0] + aIPc[ii * NPcoef + 1]*(1./Tk-1./Tr) +
                    aIPc[ii * NPcoef + 2]*log(Tk/Tr) + aIPc[ii * NPcoef + 3]*(Tk-Tr) +
                    aIPc[ii * NPcoef + 4]*(Tk*Tk-Tr*Tr);
    return G_ex_par;
}

/// Pitzer parameters at T of interest (6 term)
double TPitzer::G_ex_par6(long int ii)
{
    double Tr, G_ex_par;

    Tr = 298.15;
    G_ex_par = aIPc[ii * NPcoef + 0] + aIPc[ii * NPcoef + 1]*(1./Tk-1./Tr) +
                    aIPc[ii * NPcoef + 2]*log(Tk/Tr) + aIPc[ii * NPcoef + 3]*(Tk-Tr) +
                    aIPc[ii * NPcoef + 4]*(Tk*Tk-Tr*Tr) + aIPc[ii * NPcoef + 5]*(1/(Tk*Tk)-1/(Tr*Tr));
    return G_ex_par;
}


/// Pitzer parameters at T of interest (8 term)
double TPitzer::G_ex_par8(long int ii)
{
    double G_ex_par;

    G_ex_par = aIPc[ii * NPcoef + 0] + aIPc[ii * NPcoef + 1]*Tk + aIPc[ii * NPcoef + 2]/Tk +
                    aIPc[ii * NPcoef + 3]*log(Tk) + aIPc[ii * NPcoef + 4]/(Tk-263.) +
                    aIPc[ii * NPcoef + 5]*Tk*Tk + aIPc[ii * NPcoef + 6]/(680.-Tk) +
                    aIPc[ii * NPcoef + 7]/(Tk-227.);
    return G_ex_par;
}


/// first T derivative of Pitzer parameters (5-term)
double TPitzer::S_ex_par5(long int ii)
{
    double S_ex_par;

    S_ex_par = (-1.) * aIPc[ii * NPcoef + 1]*pow(Tk, (-2.)) + aIPc[ii * NPcoef + 2]*pow(Tk, (-1.)) +
                    aIPc[ii * NPcoef + 3] + 2. * aIPc[ii * NPcoef + 4]*Tk;

    return S_ex_par;
}

/// first T derivative of Pitzer parameters (6-term)
double TPitzer::S_ex_par6(long int ii)
{
    double S_ex_par;

    S_ex_par = (-1.) * aIPc[ii * NPcoef + 1]*pow(Tk, (-2.)) + aIPc[ii * NPcoef + 2]*pow(Tk, (-1.)) +
                    aIPc[ii * NPcoef + 3] + 2. * aIPc[ii * NPcoef + 4]*Tk - 2. * aIPc[ii * NPcoef + 5]/pow(Tk, (3.));

    return S_ex_par;
}


/// first T derivative of Pitzer parameters (8-term)
double TPitzer::S_ex_par8(long int ii)
{
    double S_ex_par;

    S_ex_par = aIPc[ii * NPcoef + 1] - aIPc[ii * NPcoef + 2] * pow(Tk, (-2.)) + aIPc[ii * NPcoef + 3] * pow(Tk, (-1.)) -
                    aIPc[ii * NPcoef + 4] * pow((Tk -263.), (-2.)) + 2. * aIPc[ii * NPcoef + 5] * Tk +
                    aIPc[ii * NPcoef + 6] * pow((680. - Tk), (-2.)) - aIPc[ii * NPcoef + 7] * pow((Tk - 227.), (-2.));

    return S_ex_par;
}


/// second T derivative of Pitzer parameters (5-term)
double TPitzer::CP_ex_par5(long int ii)
{
    double CP_ex_par;

    CP_ex_par = 2. * aIPc[ii * NPcoef + 1] *pow(Tk, (-3.)) - aIPc[ii * NPcoef + 2] *pow(Tk, (-2.)) +
                        2. * aIPc[ii * NPcoef + 4];

    return CP_ex_par;
}

/// second T derivative of Pitzer parameters (6-term)
double TPitzer::CP_ex_par6(long int ii)
{
    double CP_ex_par;

    CP_ex_par = 2. * aIPc[ii * NPcoef + 1] *pow(Tk, (-3.)) - aIPc[ii * NPcoef + 2] *pow(Tk, (-2.)) +
                        2. * aIPc[ii * NPcoef + 4] + 6. * aIPc[ii * NPcoef + 5] / pow(Tk, (4.));

    return CP_ex_par;
}


/// second T derivative of Pitzer parameters (8-term)
double TPitzer::CP_ex_par8(long int ii)
{
    double CP_ex_par;

    CP_ex_par = 2. * aIPc[ii * NPcoef + 2] * pow(Tk, (-3.)) - aIPc[ii * NPcoef + 3] * pow(Tk, (-2.))
                    + 2. * aIPc[ii * NPcoef + 4] * pow((Tk - 263.), (-3.)) + 2. * aIPc[ii * NPcoef + 5] +
                    2. * aIPc[ii * NPcoef + 6] * pow((680. -Tk), (-3.)) + 2. * aIPc[ii * NPcoef + 7] * pow((Tk - 227.),(-3.));

    return CP_ex_par;
}


double TPitzer::setvalue(long int ii, int Gex_or_Sex)
{
    double value = 0.;
    //   int Gex_or_Sex == 0 -> Gex (unchanged formula for PT correction of interaction params used)
    //	  int Gex_or_Sex == 1 -> Sex (first temperature derivative)
    //    int Gex_or_Sex == 2 -> CPex (second temperature derivative)
    if(Gex_or_Sex==0)
    {
        if( NPcoef == 5 )
        {
            value = G_ex_par5(ii);
        }
        else if( NPcoef == 6 )
        {
            value = G_ex_par6(ii);
        }
        else if( NPcoef == 8 ){
            value = G_ex_par8(ii);
        }
        else Error( "PTcalc", "PitzerHMW: Invalid number of coefficients to describe T dependence");
    }
    else if(Gex_or_Sex==1)
    {
        if ( NPcoef == 5)
        {
            value = S_ex_par5(ii);
        }
        else if ( NPcoef == 6)
        {
            value = S_ex_par6(ii);
        }
        else if( NPcoef == 8)
        {
            value = S_ex_par8(ii);
        }
        else Error( "PTcalc", "PitzerHMW: Invalid number of coefficients to describe T dependence");
    }
    else if(Gex_or_Sex==2)
    {
        if ( NPcoef == 5)
        {
            value = CP_ex_par5(ii);
        }
        else if ( NPcoef == 6)
        {
            value = CP_ex_par6(ii);
        }
        else if( NPcoef == 8)
        {
        value = CP_ex_par8(ii);
        }
        else Error( "PTcalc", "PitzerHMW: Invalid number of coefficients to describe T dependence");
    }
    else Error ( "PTcalc", "PitzerHMW: Only first and second temperature derivatives of activity function are implemented" );

    return value;
}


/// Copy data from arIPx, arIPc, arDCc to internal structures
void TPitzer::PTcalc( int Gex_or_Sex )
{
    // if G_or_ex == 1, then the parameters used in the activity coefficient calculation
    // are given the values of aIP (-> for scaled and unscaled activity coeffs). If G_or_ex
    // not equal 1,then the parameters for excess property calculation will be written into the
    // the interaction parameters
    long int ii, ic, ia, in, i;
    double Tr = 298.15;
    double N0 = 6.0221415e23;      // Avogadro
    double k = 1.3806505e-23;      // Boltzmann
    double el = 1.60217635e-19;    // Coulomb charge unit
    double eps0 = 8.854187817e-12; // Dielectricity constant vacuum
    double pi = 3.141592654;
    double Rho, Eps, const_term;

    double drho_term1, drho_term2, drho_term3, drho_term4,
                deps_term1, deps_term2, deps_term3, deps_term4,
                dTk_term1, dTk_term2, dTk_term3;


    // PT correction of interaction parameters
    for( ii=0; ii<NPar; ii++ )
    {

        switch( aIPx[ii * MaxOrd + 3] )  // type of table
        {
            case bet0_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( ia<0||ic<0, "PTcalc", "Cation and anion index needed here"  );
                Bet0[ic][ia] = setvalue(ii, Gex_or_Sex);
                break;

            case bet1_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( ia<0||ic<0, "PTcalc", "Cation and anion index needed here"  );
                Bet1[ic][ia] = setvalue(ii, Gex_or_Sex);
                break;

            case bet2_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( ia<0||ic<0, "PTcalc", "Cation and anion indexes needed here"  );

                Bet2[ic][ia] = setvalue(ii, Gex_or_Sex);
                break;

            case Cphi_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( ia<0||ic<0, "PTcalc", "Cation and anion indexes needed here"  );

                Cphi[ic][ia] = setvalue(ii, Gex_or_Sex);
                break;

            case Alp1_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( ia<0||ic<0, "PTcalc", "Cation and anion indexes needed here"  );

                Alp1[ic][ia] = setvalue(ii, Gex_or_Sex);
                break;

            case Alp2_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( ia<0||ic<0, "PTcalc", "Cation and anion indexes needed here"  );

                Alp2[ic][ia] = setvalue(ii, Gex_or_Sex);
                break;

            case Lam_:
                in = getIn( aIPx[ii * MaxOrd + 0] );
                if( in < 0 )
                {
                    in = getIn( aIPx[ii * MaxOrd + 1] );
                    ic = getIc( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                ErrorIf( in<0||ic<0, "PTcalc", "Cation and neutral species indexes needed here"  );

                Lam[in][ic] = setvalue(ii, Gex_or_Sex);
                break;

            case Lam1_:
                in = getIn( aIPx[ii * MaxOrd + 0] );
                if( in < 0 )
                {
                    in = getIn( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                }
                else
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( in<0||ia<0, "PTcalc", "Parameters must be anion and neutral species index"  );

                Lam1[in][ia] = setvalue(ii, Gex_or_Sex);
                break;

            case Lam2_:
                in = getIn( aIPx[ii * MaxOrd + 0] );
                i = getIn( aIPx[ii * MaxOrd + 1] );
                ErrorIf( i<0||in<0, "PTcalc", "Only indexes of neutral species needed here"  );

                Lam2[(size_t)( in*Nn + i )] = setvalue(ii, Gex_or_Sex);
                Lam2[(size_t)( i*Nn + in )] = Lam2[(size_t)( in*Nn + i )];
                break;

            case Theta_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                i = getIc( aIPx[ii * MaxOrd + 1] );
                ErrorIf( i<0||ic<0, "PTcalc", "Only indexes of cations needed here"  );

                Theta[ic][i] = setvalue(ii, Gex_or_Sex);
                Theta[i][ic] = Theta[ic][i]; // fix DM 22.04.2022 one parameter independent of index
                break;

            case Theta1_:
                ia = getIa( aIPx[ii * MaxOrd + 0] );
                i = getIa( aIPx[ii * MaxOrd + 1] );
                ErrorIf( i<0||ia<0, "PTcalc", "Only indexes of anions needed here"  );

                Theta1[ia][i] = setvalue(ii, Gex_or_Sex);
                Theta1[i][ia] = Theta1[ia][i]; // fix DM 22.04.2022 one parameter independent of index
                break;

            case Psi_:
                ic = getIc( aIPx[ii * MaxOrd + 0] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 1] );
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                    i =  getIc( aIPx[ii * MaxOrd + 2] );
                }
                else
                {
                    i =  getIc( aIPx[ii * MaxOrd + 1] );
                    if( i<0 )
                    {
                        ia = getIa( aIPx[ii * MaxOrd + 1] );
                        i =  getIc( aIPx[ii * MaxOrd + 2] );
                    }
                    else
                        ia = getIa( aIPx[ii * MaxOrd + 2] );
                }
                ErrorIf( ic<0||ia<0||i<0, "PTcalc", "Index of anion and 2 indexes of cations needed here"  );

                Psi[ic][i][ia] = setvalue(ii, Gex_or_Sex);
                Psi[i][ic][ia] = Psi[ic][i][ia]; // ca-ca-an
                break;

            case Psi1_:
                ia = getIa( aIPx[ii * MaxOrd + 0] );
                if( ia < 0 )
                {
                    ia = getIa( aIPx[ii * MaxOrd + 1] );
                    ic = getIc( aIPx[ii * MaxOrd + 0] );
                    i =  getIa( aIPx[ii * MaxOrd + 2] );
                }
                else
                {
                    i =  getIa( aIPx[ii * MaxOrd + 1] );
                    if( i<0 )
                    {
                        ic = getIc( aIPx[ii * MaxOrd + 1] );
                        i =  getIa( aIPx[ii * MaxOrd + 2] );
                    }
                    else
                        ic = getIc( aIPx[ii * MaxOrd + 2] );
                }
                ErrorIf( ic<0||ia<0||i<0, "PTcalc", "Indexes of 2 anions and one cation needed here"  );

                Psi1[ia][i][ic] = setvalue(ii, Gex_or_Sex);
                Psi1[i][ia][ic] = Psi1[ia][i][ic]; // an-an-ca
                break;

            case Zeta_:
                in = getIn( aIPx[ii * MaxOrd + 0] );
                if( in < 0 )
                {
                    in = getIn( aIPx[ii * MaxOrd + 1] );
                    if( in < 0 )
                        in = getIn( aIPx[ii * MaxOrd + 2] );
                }
                ic = getIc( aIPx[ii * MaxOrd + 1] );
                if( ic < 0 )
                {
                    ic = getIc( aIPx[ii * MaxOrd + 2] );
                    if( ic < 0 )
                        ic = getIc( aIPx[ii * MaxOrd + 0] );
                }
                ia = getIa( aIPx[ii * MaxOrd + 2] );
                if( ia < 0 )
                {
                    ia = getIa( aIPx[ii * MaxOrd + 0] );
                    if( ia < 0 )
                        ia = getIa( aIPx[ii * MaxOrd + 1] );
                    }
                ErrorIf( ic<0||ia<0||in<0, "PTcalc",
                        "Index of neutral species, index of cation and index of anion needed here"  );
                Zeta[in][ic][ia] = setvalue(ii, Gex_or_Sex);

                break;

        case Eta_:
            ic = getIc( aIPx[ii * MaxOrd + 0] );
            if( ic < 0 )
            {
                ic = getIc( aIPx[ii * MaxOrd + 1] );
                in = getIn( aIPx[ii * MaxOrd + 0] );
                i =  getIc( aIPx[ii * MaxOrd + 2] );
            }
            else
            {
                i =  getIc( aIPx[ii * MaxOrd + 1] );
                if( i<0 )
                {
                    in = getIn( aIPx[ii * MaxOrd + 1] );
                    i =  getIc( aIPx[ii * MaxOrd + 2] );
                }
                else
                    in = getIn( aIPx[ii * MaxOrd + 2] );
            }
            ErrorIf( ic<0||in<0||i<0, "PTcalc", "Index of neutral and 2 indexes of cations needed here"  );

            Eta[ic][i][in] = setvalue(ii, Gex_or_Sex);
            Eta[i][ic][in] = Eta[ic][i][in]; // ca-ca-n
            break;

        case Eta1_:
            ia = getIa( aIPx[ii * MaxOrd + 0] );
            if( ia < 0 )
            {
                ia = getIa( aIPx[ii * MaxOrd + 1] );
                in = getIn( aIPx[ii * MaxOrd + 0] );
                i =  getIa( aIPx[ii * MaxOrd + 2] );
            }
            else
            {
                i =  getIa( aIPx[ii * MaxOrd + 1] );
                if( i<0 )
                {
                    in = getIn( aIPx[ii * MaxOrd + 1] );
                    i =  getIa( aIPx[ii * MaxOrd + 2] );
                }
                else
                    in = getIn( aIPx[ii * MaxOrd + 2] );
            }
            ErrorIf( in<0||ia<0||i<0, "PTcalc", "Indexes of 2 anions and one neutral needed here"  );

            Eta1[ia][i][in] = setvalue(ii, Gex_or_Sex);
            Eta1[i][ia][in] = Eta1[ia][i][in]; // an-an-n
            break;


            default:
                break;
        }
    }

    buildSparsity();

    // KCl Parameter correction for MacInnes convention scaling
    // parameters from PHREEQC database pitzer.dat
    double McI_par_array[13][5] =
    {	{0.04835,	0,	0,	5.79E-04,	0},		//PT_B0_KCl
        {0.2122,	0,	0,	1.07E-03,	0},		//PT_B1_KCl
        {-0.00084,	0,	0,	-5.10E-05,	0},		//PT_Cphi_KCl
        {0.1298,	0,	0,	0,	0},				//PT_B0_KOH
        {0.32,	0,	0,	0,	0},					//PT_B1_KOH
        {0.0041,	0,	0,	0,	0},				//PT_Cphi_KOH
        {0.1775,	0,	0,	-3.08E-04,	0},		//PT_B0_HCl
        {0.2945,	0,	0,	1.42E-04,	0},		//PT_B1_HCl
        {0.0008,	0,	0,	6.21E-05,	0},		//PT_Cphi_HCl
        {0.005,	0,	0,	0,	0},					//PT_Theta_KH
        {-0.011,	0,	0,	0,	0},				//PT_Psi_KHCl
        {-0.050,	0,	0,	0,	0},				//PT_Theta_ClOH
        {-0.006,	0,	0,	0,	0}				//PT_Psi_ClOHK
    };

    for( int i1=0; i1<13; i1++ ) {
        McI_PT_array[i1] = McI_par_array[i1][0] + McI_par_array[i1][1]*(1./Tk-1./Tr) + McI_par_array[i1][2]*log(Tk/Tr) +
                        McI_par_array[i1][3]*(Tk-Tr) + McI_par_array[i1][4]*(Tk*Tk-Tr*Tr);
    }

    // Calculation of Debye-H�ckel Parameter and its derivatives
    Rho = RhoW[0];
    Eps = EpsW[0];

    drho_term1 = pow(RhoW[0], 0.5);
    drho_term2 = (0.5* pow(RhoW[0], (-0.5))* RhoW[1]);
    drho_term3 = -0.25 * pow(RhoW[0], (-1.5)) * pow(RhoW[1], 2.);
    drho_term4 = (0.5* pow(RhoW[0], -(0.5))* RhoW[2]);
    deps_term1 = pow(EpsW[0], (-3./2.) );
    deps_term2 = (-3./2. * pow(EpsW[0], (-5./2.)) *EpsW[1]);
    deps_term3 = 15./4. * pow(EpsW[0], (-7./2.)) * pow(EpsW[1], 2.);
    deps_term4 = (-3./2. * pow(EpsW[0], (-5./2.)) *EpsW[2]);
    dTk_term1 = pow(Tk, -3./2.);
    dTk_term2 = (-3./2. * pow(Tk, (-5./2.)));
    dTk_term3 = 15./4. * pow(Tk, (-7./2.));

    // Aphi
    Aphi = (1./3.) * pow((2.*pi*N0*Rho*1000.),0.5) * pow((el*el)/(Eps*4.*pi*eps0*k*Tk),1.5);
    ErrorIf( fabs(Aphi) < 1e-9, "Pitzer model",
            "Error: DH parameter A was not calculated - no values of RhoW and EpsW !" );

    // dAphidT
    const_term = 1./3. * pow((2.*pi*N0*1000.),0.5) * pow(el*el/(4.*pi*eps0*k),1.5);
    dAphidT = const_term*( (0.5* pow(RhoW[0], -0.5)* RhoW[1]) * pow(EpsW[0], -3./2. )                * pow(Tk, -3./2.) +
                            pow(RhoW[0], 0.5)              * (-3./2. * pow(EpsW[0], -5./2.) *EpsW[1]) * pow(Tk, -3./2.) +
                            pow(RhoW[0], 0.5)              * pow(EpsW[0], -3./2.)                * (-3./2. *pow(Tk, -5./2.)) );

    // d2AphidT2
    d2AphidT2 = const_term * (
            ( (drho_term3 + drho_term4) * deps_term1 * dTk_term1 +
                drho_term2 * deps_term2 * dTk_term1 +
                drho_term2 * deps_term1 * dTk_term2 ) 			+
            ( drho_term2 * deps_term2 * dTk_term1 +
                drho_term1 * (deps_term3 + deps_term4) * dTk_term1 +
                drho_term1 * deps_term2 * dTk_term2 )			+
            ( drho_term2 * deps_term1 * dTk_term2 +
                drho_term1 * deps_term2 * dTk_term2 +
                drho_term1 * deps_term1 * dTk_term3 )  				);

}


void TPitzer::calcSizes()
{
    long int jj;

    Nc = Na = Nn = 0;
    for( jj=0; jj<NComp-1; jj++ ) // -1 = no check H2O
    {
        if( aZ[jj] > 0)
            Nc++;
        else if( aZ[jj] < 0 )
            Na++;
        else
            Nn++;
    }
    Ns = NComp-1;  // index of water-solvent
}



/// Lists of the nonzero interaction parameters, in the order of the table loops
void TPitzer::buildSparsity()
{
    SparseTables& t = sp_;
    t = SparseTables();
    t.anOfCat.resize( (size_t)Nc ); t.catOfAn.resize( (size_t)Na );
    t.psiA.resize( (size_t)( Nc*Nc ) ); t.psi1C.resize( (size_t)( Na*Na ) );
    t.psiCC.resize( (size_t)Na ); t.psi1AA.resize( (size_t)Nc );
    t.zetaNA.resize( (size_t)Nc ); t.zetaNC.resize( (size_t)Na ); t.zetaCA.resize( (size_t)Nn );
    t.etaMC.resize( (size_t)Nc ); t.etaN.resize( (size_t)Nn );
    t.eta1XA.resize( (size_t)Na ); t.eta1N.resize( (size_t)Nn );
    t.lam2N.resize( (size_t)Nn );
    for( int n = 0; n < Nn; n++ )
        for( int n1 = 0; n1 < Nn; n1++ )
            if( Lam2[(size_t)( n*Nn + n1 )] != 0. )
            {
                t.lam2N[(size_t)n].push_back( n1 );
                if( n1 >= n ) t.lam2.push_back( { n, n1 } );
            }
    for( int c = 0; c < Nc; c++ )
        for( int a = 0; a < Na; a++ )
        {
            if( Bet0[c][a] != 0. || Bet1[c][a] != 0. || Bet2[c][a] != 0. || Cphi[c][a] != 0. )
            {
                t.pairs.push_back( c*(int)Na + a );
                t.anOfCat[(size_t)c].push_back( a );
            }
            if( Bet1[c][a] != 0. || Bet2[c][a] != 0. )
                t.pairsB12.push_back( c*(int)Na + a );
        }
    for( int a = 0; a < Na; a++ )
        for( int c = 0; c < Nc; c++ )
            if( Bet0[c][a] != 0. || Bet1[c][a] != 0. || Bet2[c][a] != 0. || Cphi[c][a] != 0. )
                t.catOfAn[(size_t)a].push_back( c );
    for( int c = 0; c < Nc; c++ )
        for( int c1 = 0; c1 < Nc; c1++ )
            for( int a = 0; a < Na; a++ )
                if( Psi[c][c1][a] != 0. )
                    t.psiA[(size_t)( c*Nc + c1 )].push_back( a );
    for( int a = 0; a < Na; a++ )
        for( int a1 = 0; a1 < Na; a1++ )
            for( int c = 0; c < Nc; c++ )
                if( Psi1[a][a1][c] != 0. )
                    t.psi1C[(size_t)( a*Na + a1 )].push_back( c );
    for( int x = 0; x < Na; x++ )
        for( int c = 0; c < Nc-1; c++ )
            for( int c1 = c+1; c1 < Nc; c1++ )
                if( Psi[c][c1][x] != 0. )
                    t.psiCC[(size_t)x].push_back( { c, c1 } );
    for( int m = 0; m < Nc; m++ )
        for( int a = 0; a < Na-1; a++ )
            for( int a1 = a+1; a1 < Na; a1++ )
                if( Psi1[a][a1][m] != 0. )
                    t.psi1AA[(size_t)m].push_back( { a, a1 } );
    for( int n = 0; n < Nn; n++ )
        for( int c = 0; c < Nc; c++ )
            for( int a = 0; a < Na; a++ )
                if( Zeta[n][c][a] != 0. )
                    t.zeta.push_back( { n, c, a } );
    for( int m = 0; m < Nc; m++ )
        for( int n = 0; n < Nn; n++ )
            for( int a = 0; a < Na; a++ )
                if( Zeta[n][m][a] != 0. )
                    t.zetaNA[(size_t)m].push_back( { n, a } );
    for( int x = 0; x < Na; x++ )
        for( int n = 0; n < Nn; n++ )
            for( int c = 0; c < Nc; c++ )
                if( Zeta[n][c][x] != 0. )
                    t.zetaNC[(size_t)x].push_back( { n, c } );
    for( int n = 0; n < Nn; n++ )
        for( int c = 0; c < Nc; c++ )
            for( int a = 0; a < Na; a++ )
                if( Zeta[n][c][a] != 0. )
                    t.zetaCA[(size_t)n].push_back( { c, a } );
    for( int c = 0; c < Nc-1; c++ )
        for( int c1 = c+1; c1 < Nc; c1++ )
            for( int n = 0; n < Nn; n++ )
                if( Eta[c][c1][n] != 0. )
                    t.etaU.push_back( { c, c1, n } );
    for( int m = 0; m < Nc; m++ )
        for( int c1 = 0; c1 < Nc; c1++ )
            for( int n = 0; n < Nn; n++ )
                if( Eta[m][c1][n] != 0. )
                    t.etaMC[(size_t)m].push_back( { c1, n } );
    for( int n = 0; n < Nn; n++ )
        for( int c = 0; c < Nc-1; c++ )
            for( int c1 = c+1; c1 < Nc; c1++ )
                if( Eta[c][c1][n] != 0. )
                    t.etaN[(size_t)n].push_back( { c, c1 } );
    for( int a = 0; a < Na-1; a++ )
        for( int a1 = a+1; a1 < Na; a1++ )
            for( int n = 0; n < Nn; n++ )
                if( Eta1[a][a1][n] != 0. )
                    t.eta1U.push_back( { a, a1, n } );
    for( int x = 0; x < Na; x++ )
        for( int a1 = 0; a1 < Na; a1++ )
            for( int n = 0; n < Nn; n++ )
                if( Eta1[x][a1][n] != 0. )
                    t.eta1XA[(size_t)x].push_back( { a1, n } );
    for( int n = 0; n < Nn; n++ )
        for( int a = 0; a < Na-1; a++ )
            for( int a1 = a+1; a1 < Na; a1++ )
                if( Eta1[a][a1][n] != 0. )
                    t.eta1N[(size_t)n].push_back( { a, a1 } );
}


/// Calculate Etheta and Ethetap factors.
/// Reference: Anderson (2005), p. 610
template<class R>
void TPitzer::EcalcT( State<R>& /*s*/, double z, double z1, const R& I1, double DH_term,
        R& Etheta, R& Ethetap )
{
    if constexpr ( std::is_same_v<R, double> )
    {
        // The result depends only on the four inputs, and a call repeats the same few charge pairs many times:
        // keep the results for the current ionic strength and Debye-Hueckel term.
        if( I1 != ecalcI_ || DH_term != ecalcDH_ )
        {
            ecalcMemo_.clear();
            ecalcI_ = I1;
            ecalcDH_ = DH_term;
        }
        for( const auto& e : ecalcMemo_ )
            if( e.z == z && e.z1 == z1 )
            {
                Etheta = e.Et;
                Ethetap = e.Etp;
                return;
            }
        EcalcRawT<double>( z, z1, I1, DH_term, Etheta, Ethetap );
        ecalcMemo_.push_back( { z, z1, Etheta, Ethetap } );
    }
    else
    {
        // One derivative evaluation has one ionic strength; the caller clears this memo before it
        for( const auto& e : ecalcMemoD_ )
            if( e.z == z && e.z1 == z1 )
            {
                Etheta = e.Et;
                Ethetap = e.Etp;
                return;
            }
        // Etheta and Ethetap depend on the ionic strength only: take one derivative in I,
        // then apply the chain rule to all directions
        using D1 = gems3k::DualN<1>;
        D1 Ii( I1.v );
        Ii.d[0] = 1.;
        D1 e, ep;
        EcalcRawT<D1>( z, z1, Ii, DH_term, e, ep );
        Etheta = chain( I1, e.v, e.d[0] );
        Ethetap = chain( I1, ep.v, ep.d[0] );
        ecalcMemoD_.push_back( { z, z1, Etheta, Ethetap } );
    }
}

void TPitzer::Ecalc( double z, double z1, double I1, double DH_term,
        double& Etheta, double& Ethetap)
{
    State<double> st = dState();
    EcalcT<double>( st, z, z1, I1, DH_term, Etheta, Ethetap );
}

template<class R>
void TPitzer::EcalcRawT( double z, double z1, const R& I1, double DH_term,
        R& Etheta, R& Ethetap )
{
    long int k, m;
    R xMN, xMM, xNN, x1;
    R zet=0., dzdx=0.;
    R bk[23], dk[23];
    R JMN=0., JpMN=0., JMM=0., JpMM=0., JNN=0., JpNN=0.;

    // no ions: the pair terms are multiplied by zero molalities, so give finite zeros
    using gems3k::value_of;
    if( value_of( I1 ) <= 0. )
    {
        Etheta = 0.;
        Ethetap = 0.;
        return;
    }

    // parameters for ak1 and ak2 values from Pitzer 1991
    static double ak1[21] = {  1.925154014814667, -0.060076477753119, -0.029779077456514,
                      -0.007299499690937,  0.000388260636404,  0.000636874599598,
                       0.000036583601823, -0.000045036975204, -0.000004537895710,
                       0.000002937706971,  0.000000396566462, -0.000000202099617,
                      -0.000000025267769,  0.000000013522610,  0.000000001229405,
                      -0.000000000821969, -0.000000000050847,  0.000000000046333,
                       0.000000000001943, -0.000000000002563, -0.000000000010991 };

    static double ak2[23] = {  0.628023320520852,  0.462762985338493,  0.150044637187895,
                      -0.028796057604906, -0.036552745910311, -0.001668087945272,
                       0.006519840398744,  0.001130378079086, -0.000887171310131,
                      -0.000242107641309,  0.000087294451594,  0.000034682122751,
                      -0.000004583768938, -0.000003548684306, -0.000000250453880,
                       0.000000216991779,  0.000000080779570,  0.000000004558555,
                      -0.000000006944757, -0.000000002849257,  0.000000000237816,
                       0.0, 0.0 };

    xMN= 6. * z*z1 * DH_term * pow(I1,0.5);
    xMM= 6. * z1*z1 * DH_term * pow(I1,0.5);
    xNN= 6. * z*z * DH_term * pow(I1,0.5);

    for( k=1; k<=3; k++ )
    {
        if( k==1)
            x1=xMN;
        else if( k==2 )
            x1=xMM;
        else
          x1=xNN;

        if( x1 <= 1 )
        {
            int sign = (x1<0)?(-1):(1);
            zet = sign * 4.0 * pow(fabs(x1), 0.2) - 2.0;
            dzdx = sign * 0.8 * 1./pow(fabs(x1),(0.8));
                // zet=4.0 * pow(x1, 0.2) - 2.0;
                // dzdx=0.8 * pow(x1,(-0.8));
            bk[22] = 0.; bk[21] = 0.;
            dk[21] = 0.; dk[22] = 0.;
            for( m=20; m>=0; m--)
            {
                bk[m]= zet * bk[m+1] - bk[m+2] + ak1[m];
                dk[m]= bk[m+1] + zet * dk[m+1]- dk[m+2];
            }
        }

        else if( x1 > 1)
        {
            zet=-22.0/9.0 + (40.0/9.0) * 1./pow(x1,(0.1));
            dzdx= (-40.0/90.) * 1./pow(x1,(11./10.));
            bk[22]=0.; bk[21]=0.;
            dk[21]=0.; dk[22]=0.;
            for( m=20; m>=0; m--)
            {
                bk[m] = zet *bk[m+1] - bk[m+2] + ak2[m];
                dk[m]=  bk[m+1] + zet *dk[m+1] - dk[m+2];
            }
        }

        if( k == 1 )
        {
            JMN=0.25*x1 -1. + 0.5* (bk[0]-bk[2]);
            JpMN=0.25 + 0.5*dzdx*(dk[0]-dk[2]);
        }

        else if( k==2 )
        {
            JMM=0.25*x1 -1. + 0.5*(bk[0]-bk[2]);
            JpMM=0.25 + 0.5*dzdx*(dk[0]-dk[2]);
        }

        else
        {
            JNN=0.25*x1 -1. +0.5*(bk[0]-bk[2]);
            JpNN=0.25 +0.5*dzdx*(dk[0]-dk[2]);
        }
    } //k

    Etheta=((z*z1) /(4.0*I1)) * (JMN - 0.5*JMM - 0.5*JNN);
    Ethetap= - (Etheta/I1) +((z*z1)/(8.0*I1*I1)) *(xMN*JpMN - 0.5*xMM*JpMM - 0.5*xNN*JpNN);
}

void TPitzer::EcalcRaw( double z, double z1, double I1, double DH_term,
        double& Etheta, double& Ethetap)
{
    EcalcRawT<double>( z, z1, I1, DH_term, Etheta, Ethetap );
}

/// Calculate Z-Term, Pitzer-Toughreact Report 2006, equation (A8)
template<class R>
R TPitzer::Z_TermT( State<R>& s )
{
    R Zan=0., Zca=0., Z;
    long int a, c;

    for( a=0; a<Na; a++)
        Zan += za[a]*s.ma[a];

    for( c=0; c<Nc; c++)
        Zca +=zc[c]*s.mc[c];

    Z = fabs(Zan) + Zca;

    return Z;
}

double TPitzer::Z_Term()
{
    State<double> st = dState();
    return Z_TermT( st );
}


/// Calculate Ionic Strength; sets s.I and returns its square root
template<class R>
R TPitzer::IonicStrT( State<R>& s )
{
    R Ia=0., Ic=0., IS;
    long int a, c;

    for( a=0; a<Na; a++ )
        Ia += za[a]*za[a]* s.ma[a];

    for( c=0; c<Nc; c++ )
        Ic += zc[c]* zc[c]* s.mc[c];

    IS =0.5*(Ia+Ic);
    s.I=IS;

    if( IS == 0. )   // no ions: a constant zero, so an exact slope stays finite
        return R( 0. );
    return pow(IS,0.5);
}

double TPitzer::IonicStr( double& I1 )
{
    State<double> st = dState();
    const double r = IonicStrT( st );
    I1 = I;
    return r;
}


/// Calculate osmotic coefficient and ln activity of water-solvent
template<class R>
R TPitzer::lnActivityH2OT( State<R>& s, double DH_term )
{
    R OC1, OC2, h1, h2, B3, C, OC3, OC3a, Phiphi,
            OC4, OC4a, Phiphi1, OC5, OC5a, OC5b, OC6, OC6a, OC6b, OC6c, OCges, OCmol, OC, Lna;
    double alp, alp1, z, z1;
    R Etheta=0., Ethetap=0.;
    long int a, c, n, c1, a1;

    // Term OC1, Pitzer-Toughreact Report 2006, equation (A2)
    OC1 = (-(DH_term*pow(s.I,1.5)) / (1.+1.2*s.Is) );

    // Term OC2
    OC2 = 0.; alp = alp1 = 0.; C = h1 = h2 = B3 = 0.;
    for( const int ca : sp_.pairs )   // a pair with all parameters zero adds zero
    {
        c = ca / Na; a = ca % Na;
        {
            getAlp(  c,  a, alp, alp1 );
            if (!essentiallyEqual(Alp1[c][a],0.0))
                alp=Alp1[c][a];
            if (!essentiallyEqual(Alp2[c][a],0.0))
                alp1=Alp2[c][a];
            C = s.pairC[(size_t)(c*Na+a)];
            h1=alp*s.Is;
            h2=alp1*s.Is;
            if ( approximatelyZero(alp1) )
                B3 = Bet0[c][a]+ Bet1[c][a]*exp(-h1);
            else
                B3 = Bet0[c][a]+ Bet1[c][a]*exp(-h1)+(Bet2[c][a]*exp(-h2)); //Pitzer-Toughreact Report 2006 equation (A9)
            OC2 +=(s.mc[c]*s.ma[a]*(B3+s.Zfac*(C) ));
            B3 = 0.0;
        }
    }

    // Term OC3
    OC3 = 0.; OC3a = 0.;
    for( c=0; c<(Nc-1); c++ )
    {
        for( c1=c+1; c1<Nc; c1++ )
        {
            for( const int a2 : sp_.psiA[(size_t)( c*Nc + c1 )] )
                OC3a += (s.ma[a2]*Psi[c][c1][a2]);
            z=zc[c];
            z1=zc[c1];
            EcalcT( s, z, z1, s.I, Aphi, Etheta,Ethetap);
            Phiphi = Theta[c][c1] + Etheta + Ethetap * s.I;// * sqrt(I);	 Pitzer-Toughreact Report 2006, equation (A14)
            OC3 += (s.mc[c]*s.mc[c1]*(Phiphi + OC3a));
            OC3a = 0.0;
        }
    }

    // Term OC4
    OC4 = 0.; OC4a = 0.;
    for( a=0; a<(Na-1); a++)
    {
        for( a1=a+1; a1<Na; a1++)
        {
            for( const int c2 : sp_.psi1C[(size_t)( a*Na + a1 )] )
                OC4a += (s.mc[c2]*Psi1[a][a1][c2]);
            z=za[a];
            z1=za[a1];
            EcalcT( s, z, z1, s.I, Aphi, Etheta,Ethetap);
            Phiphi1 = Theta1[a][a1] + Etheta + Ethetap * s.I;	// Pitzer-Toughreact Report, 2006 equation (A14)
            OC4 += (s.ma[a]*s.ma[a1]*(Phiphi1 + OC4a));
            OC4a = 0.0;
        }
    }

    // Term OC5
    OC5 = 0.; OC5a = 0.; OC5b = 0.;
    for(  n=0; n<Nn; n++)
    {
        for( c=0; c<Nc; c++)
        {
            OC5a +=(s.mn[n]*s.mc[c]*Lam[n][c]);
        }
    }

    for(  n=0; n<Nn; n++)
    {
        for( a=0; a<Na; a++)
        {
            OC5b +=(s.mn[n]*s.ma[a]*Lam1[n][a]);
        }
    }
    OC5=OC5a+OC5b;
    // neutral-neutral pairs; the interaction of a species with itself counts half (Clegg and Whitfield 1991)
    for( const auto& p2 : sp_.lam2 )
        OC5 += ( p2.first == p2.second ? 0.5 : 1. )*s.mn[p2.first]*s.mn[p2.second]*Lam2[(size_t)( p2.first*Nn + p2.second )];

    // Term OC6
    OC6 = 0.; OC6a = 0.; OC6b = 0.; OC6c = 0.;
    for( const auto& t : sp_.zeta )
    {
        n = t[0]; c = t[1]; a = t[2];
        OC6a +=(s.mn[n]*s.mc[c]*s.ma[a]*Zeta[n][c][a]);
    }

    for( const auto& t : sp_.eta1U )
    {
        a = t[0]; a1 = t[1]; n = t[2];
        OC6b += (s.mn[n]*s.ma[a1]*s.ma[a]*Eta1[a][a1][n]);
    }

    for( const auto& t : sp_.etaU )
    {
        c = t[0]; c1 = t[1]; n = t[2];
        OC6c += (s.mn[n]*s.mc[c1]*s.mc[c]*Eta[c][c1][n]);
    }

    OC6=OC6a+OC6b+OC6c;

    OCges=2.*(OC1+OC2+OC3+OC4+OC5+OC6);
    if constexpr ( std::is_same_v<R, double> )
    {
        if( s.mc == pmc )   // the model's own state reads aM as before
            OCmol= p_sum(aM, xcx, Nc)+ p_sum(aM, xax, Na)+ p_sum(aM, xnx, Nn);
        else
        {
            R sc = 0., sa = 0., sn = 0.;
            for( c=0; c<Nc; c++ ) sc += s.mc[c];
            for( a=0; a<Na; a++ ) sa += s.ma[a];
            for( n=0; n<Nn; n++ ) sn += s.mn[n];
            OCmol = sc + sa + sn;
        }
    }
    else
    {
        R sc = 0., sa = 0., sn = 0.;
        for( c=0; c<Nc; c++ ) sc += s.mc[c];
        for( a=0; a<Na; a++ ) sa += s.ma[a];
        for( n=0; n<Nn; n++ ) sn += s.mn[n];
        OCmol = sc + sa + sn;
    }
    // Activity of Water
    using gems3k::value_of;
    if( value_of( OCmol ) > 0. )
    {
        OC = 1.+ (OCges / OCmol);
        Lna =(-MwH2O/1000.)*OC*OCmol;
    }
    else   // no solutes: same value without the division by zero
        Lna =(-MwH2O/1000.)*(OCmol + OCges);

    return Lna;
}


/// retrieve Alpha parameter
void TPitzer::getAlp( long int c, long int a, double& alp, double& alp1 )
{
    if( essentiallyEqual( zc[c], 1.) || essentiallyEqual( za[a],-1.) )
    {
        alp=2.;
        alp1=12.;
    }
    else if( essentiallyEqual( zc[c], 2.) && essentiallyEqual( za[a], -2.) )
    {
        alp=1.4;
        alp1=12.;
    }
    else
    {
        alp=2.0;
        alp1=50.;
    }
}


/// Fill the cation-anion terms that lnGammaMT(), lnGammaXT() and lnActivityH2OT() use for every ion.
/// Each term is computed as in those functions, so the results do not change.
template<class R>
void TPitzer::fillPairTermsT( State<R>& s )
{
    double alp = 0., alp1 = 0.;
    s.pairB.assign( (size_t)( Nc*Na ), R( 0. ) );
    s.pairC.assign( (size_t)( Nc*Na ), R( 0. ) );
    s.pairSumC = 0.;
    for( const int ca : sp_.pairs )   // a pair with all parameters zero keeps B = C = 0
        {
            const long int c = ca / Na, a = ca % Na;
            getAlp( c, a, alp, alp1 );
            if (!essentiallyEqual(Alp1[c][a],0.0))
                alp=Alp1[c][a];
            if (!essentiallyEqual(Alp2[c][a],0.0))
                alp1=Alp2[c][a];
            const double C = Cphi[c][a]/(2.*sqrt(fabs(za[a]*zc[c])));   // Pitzer-Toughreact Report 2006, equation (A7)
            const R g1 = get_gT<R>( alp*s.Is );
            const R g2 = get_gT<R>( alp1*s.Is );
            s.pairB[(size_t)(c*Na+a)] = Bet0[c][a]+(Bet1[c][a]*g1)+ (Bet2[c][a]*g2);   // equation (A10)
            s.pairC[(size_t)(c*Na+a)] = C;
            s.pairSumC = s.pairSumC+(s.mc[c]*s.ma[a]* (C) );
        }
}


/// calculate g
template<class R>
R TPitzer::get_gT( const R& x_alp )
{
    using gems3k::value_of;
    R g = 0.0;
    if( !approximatelyZero( value_of( x_alp ) ) )
    {
        g = 2.*(1.-(1.+x_alp)*exp(-x_alp))/(x_alp*x_alp);
    }
    return g;
}

double TPitzer::get_g( double x_alp )
{
    return get_gT<double>( x_alp );
}


/// calculate gp
template<class R>
R TPitzer::get_gpT( const R& x_alp )
{
    using gems3k::value_of;
    R gp = 0.0;

    if( !approximatelyZero( value_of( x_alp ) ) )
    {
        gp = -2.*(1.-(1.+x_alp+x_alp*x_alp*0.5)*exp(-x_alp))/(x_alp*x_alp);
    }
    return gp;
}

double TPitzer::get_gp( double x_alp )
{
    return get_gpT<double>( x_alp );
}


/// Calculate F-Factor, Pitzer-Toughreact Report 2006, equation (A6)
template<class R>
R TPitzer::F_FactorT( State<R>& s, double DH_term )
{
    using gems3k::value_of;
    long int c, c1, a, a1;
    double z=0., z1=0.;
    R Etheta=0., Ethetap=0.;
    R F1, F2, Phip, F3, Phip1, F4, F;
    double alp, alp1;
    R g1, g2, B1, x_alp;

    // Term F1
    F1=-DH_term*( (s.Is/(1.+1.2*s.Is)) + 2.*log(1.+1.2*s.Is)/1.2);

    // Term F2
    F2 = 0.; Phip = 0.;
    for( c=0; c<(Nc-1); c++ )
    {
        for( c1=c+1; c1<Nc; c1++ )
        {
            z=zc[c];
            z1=zc[c1];
            EcalcT( s, z, z1, s.I, DH_term, Etheta,Ethetap);
            Phip = Ethetap;					//Pitzer-Toughreact Report 2006, equation (A16)
            F2 +=(s.mc[c]*s.mc[c1]*(Phip));
        }
    }


    // Term F3
    F3 = 0.; Phip1 = 0.;
    for( a=0; a<(Na-1); a++)
    {
        for( a1=a+1; a1<Na; a1++)
        {
            z=za[a];
            z1=za[a1];
            EcalcT( s, z, z1, s.I, DH_term, Etheta,Ethetap);
            Phip1=Ethetap;      				//Pitzer-Toughreact Report 2006, equation (A16)
            F3 +=(s.ma[a]*s.ma[a1]*(Phip1));
        }
    }


    // Term F4
    F4 = 0.; alp = alp1 = 0.; B1 = 0.;
    for( const int ca : sp_.pairsB12 )   // B1 is zero where Bet1 and Bet2 are zero
    {
        c = ca / Na; a = ca % Na;
        {
            getAlp(  c,  a, alp, alp1 );
            if (!essentiallyEqual(Alp1[c][a],0.0))
                alp=Alp1[c][a];
            if (!essentiallyEqual(Alp2[c][a],0.0))
                alp1=Alp2[c][a];
            x_alp = alp*s.Is;
            g1 = get_gpT<R>( x_alp );
            x_alp = alp1*s.Is;
            g2 = get_gpT<R>( x_alp );
            B1= (Bet1[c][a]*g1)/s.I+ (Bet2[c][a]*g2)/s.I;
            if( value_of( s.I ) > 0. )   // no ions: the term is zero
                F4 = F4+ (s.mc[c]*s.ma[a]*B1);
        }
    }
    F = F1+F2+F3+F4;
    return F;
}


/// Calculate lnGammaM - activity coefficient of a cation with index X
template<class R>
R TPitzer::lnGammaMT( State<R>& s, long int M, double DH_term )
{
    R Etheta=0., Ethetap=0.;
    long int a, n, c1, a1;
    double z, z1, Q;
    R GM1, GM2, B2, C,
                GM3, GM3a, Phi, GM4, GM5a, GM5, GM6a, GM6c, GM6, GM;

    // Calculate GM1
    GM1 = (zc[M]*zc[M])*s.Ffac;

    // Term GM2
    GM2 = 0.;
    for( const int a2 : sp_.anOfCat[(size_t)M] )
    {
        a = a2;
        C = s.pairC[(size_t)(M*Na+a)];
        B2 = s.pairB[(size_t)(M*Na+a)];
        GM2 = GM2+(s.ma[a]*(2.*B2+s.Zfac*(C)));
    }


    // Term GM3
    GM3 = 0.; GM3a = 0.;
    for( c1=0; c1<Nc; c1++)
    {
        for( const int a2 : sp_.psiA[(size_t)( M*Nc + c1 )] )
            GM3a += s.ma[a2]*Psi[M][c1][a2];
        z = zc[M];
        z1 = zc[c1];
        EcalcT( s, z, z1, s.I, DH_term ,Etheta,Ethetap);
        Phi = Theta[M][c1]+Etheta;  					// Pitzer-Toughreact Report 2006, equation (A15)

        if(c1==M)
        {
            Q=0;
        }
        else
        {
            Q=1;
        }
        GM3=GM3+Q*s.mc[c1]*(2.*Phi+ GM3a);
        GM3a= 0.0;
     }

    // Term GM4
    GM4 = 0.;
    for( const auto& p2 : sp_.psi1AA[(size_t)M] )
    {
        a = p2.first; a1 = p2.second;
        GM4=GM4+(s.ma[a]*s.ma[a1]*Psi1[a][a1][M]);
    }

    // Term GM5
    GM5a = s.pairSumC;
    GM5 = zc[M]*GM5a;


    // Term GM6
    GM6a = 0.; GM6c = 0.;
    for( n=0; n<Nn; n++)
    {
        GM6a += s.mn[n]*Lam[n][M];
    }

    for( const auto& p2 : sp_.etaMC[(size_t)M] )
    {
        c1 = p2.first; n = p2.second;
        GM6c += (s.mn[n]*s.mc[c1]*Eta[M][c1][n]);
    }

    GM6 = 2*GM6a + GM6c;

    // Neutral-cation-anion term (zeta), as in the neutral and water terms
    for( const auto& p2 : sp_.zetaNA[(size_t)M] )
    {
        n = p2.first; a = p2.second;
        GM6 += s.mn[n]*s.ma[a]*Zeta[n][M][a];
    }

    // Term GM
    GM = GM1+GM2+GM3+GM4+GM5+GM6;

    return GM;
}


/// Calculate lnGammaX - activity coefficient of an anion with index X
template<class R>
R TPitzer::lnGammaXT( State<R>& s, long int X, double DH_term )
{
    R Etheta=0., Ethetap=0.;
    long int c, n, c1, a1;
    double z, z1, Q;
    R GX1;
    R GX2, C, B2;
    R GX3, GX3a, Phi1;
    R GX4;
    R GX5a, GX5;
    R GX6a, GX6, GX6b;
    R GX;

    // Term GX1 (Pitzer-Toughreact Report 2006, equation A4)
    GX1=(za[X]*za[X])*s.Ffac;

    // Term GX2
    GX2 = 0.; C = 0.;
    for( const int c2 : sp_.catOfAn[(size_t)X] )
    {
        c = c2;
        C = s.pairC[(size_t)(c*Na+X)];
        B2 = s.pairB[(size_t)(c*Na+X)];
        GX2=GX2+(s.mc[c]*(2.*B2+s.Zfac*(C)));
    }

    // Term GX3
    GX3 = 0.; GX3a = 0.;
    for( a1=0; a1<Na; a1++)
    {
        for( const int c2 : sp_.psi1C[(size_t)( X*Na + a1 )] )
            GX3a += s.mc[c2]*Psi1[X][a1][c2];
        z = za[X];
        z1 = za[a1];
        EcalcT( s, z, z1, s.I, DH_term , Etheta,Ethetap);
        Phi1 = Theta1[X][a1]+Etheta;

        if(a1 == X)
        {
            Q = 0;
        }
        else
        {
            Q = 1;
        }
        GX3 = GX3+Q*s.ma[a1]*(2.*Phi1+GX3a);
        GX3a=0.0;
    }

    // Term GX4
    GX4 = 0.;
    for( const auto& p2 : sp_.psiCC[(size_t)X] )
    {
        c = p2.first; c1 = p2.second;
        GX4 = GX4+(s.mc[c]*s.mc[c1]*Psi[c][c1][X]);
    }

    // Term GX5
    GX5a = s.pairSumC;
    GX5 = fabs(za[X])*GX5a;

    // Term GX6
    GX6a = 0.; GX6b = 0.;
    for( n=0; n<Nn; n++)
        GX6a += s.mn[n]*Lam1[n][X];

    for( const auto& p2 : sp_.eta1XA[(size_t)X] )
    {
        a1 = p2.first; n = p2.second;
        GX6b += (s.mn[n]*s.ma[a1]*Eta1[X][a1][n]);
    }

    GX6 = 2.*GX6a + GX6b;

    // Neutral-cation-anion term (zeta), as in the neutral and water terms
    for( const auto& p2 : sp_.zetaNC[(size_t)X] )
    {
        n = p2.first; c = p2.second;
        GX6 += s.mn[n]*s.mc[c]*Zeta[n][c][X];
    }

    // Term GX
    GX = GX1+GX2+GX3+GX4+GX5+GX6;


    return GX;
}


/// Calculate lngammaN - activity coefficient of a neutral species with index N
template<class R>
R TPitzer::lnGammaNT( State<R>& s, long int N )
{
    long int c, a, c1, a1;
    R GN1, GN2, GN3, GN4, GN5, GN;

    // Term GN1
    GN1 = 0.;
    for( a=0; a<Na; a++)
        GN1 = GN1+(s.ma[a]*2.*Lam1[N][a]);

    // Term GN2
    GN2 = 0.;
    for( c=0; c<Nc; c++)
        GN2 = GN2+(s.mc[c]*2.*Lam[N][c]);
    for( const int n1 : sp_.lam2N[(size_t)N] )
        GN2 += s.mn[n1]*2.*Lam2[(size_t)( N*Nn + n1 )];

    // Term GN3
    GN3 = 0.;
    for( const auto& p2 : sp_.zetaCA[(size_t)N] )
    {
        c = p2.first; a = p2.second;
        GN3 = GN3+(s.mc[c]*s.ma[a]*Zeta[N][c][a]);
    }

    GN4 = 0.;
    for( const auto& p2 : sp_.eta1N[(size_t)N] )
    {
        a = p2.first; a1 = p2.second;
        GN4 += (s.ma[a1]*s.ma[a]*Eta1[a][a1][N]);
    }

    GN5 = 0.;
    for( const auto& p2 : sp_.etaN[(size_t)N] )
    {
        c = p2.first; c1 = p2.second;
        GN5 += (s.mc[c1]*s.mc[c]*Eta[c][c1][N]);
    }

    // Term GN
    GN = GN1+GN2+GN3+GN4+GN5;


  return GN;
}


/// Activity terms of all species for the molalities in s; the solvent entry is ln a(H2O)
template<class R>
void TPitzer::calcGammaT( State<R>& s, R* lnG )
{
    long int M, N, X;

    // Ionic Strength
    s.Is = IonicStrT( s );
    fillPairTermsT( s );

    // F-Factor, Pitzer-Toughreact Report 2006 equation (A6)
    s.Ffac = F_FactorT( s, Aphi );

    // Z- Term, Pitzer-Toughreact Report 2006 equation (A8)
    s.Zfac = Z_TermT( s );

    lnG[Ns] = lnActivityH2OT( s, Aphi );

    for( M=0; M<Nc; M++ )
        lnG[xcx[M]] = lnGammaMT( s, M, Aphi );

    for( X=0; X<Na; X++ )
        lnG[xax[X]] = lnGammaXT( s, X, Aphi );

    for( N=0; N<Nn; N++ )
        lnG[xnx[N]] = lnGammaNT( s, N );
}


/// Secants of lnGamma in molality space from plain evaluations, on a local work state:
/// the members that ExcessProp() reads do not change.
long int TPitzer::MolalitySecants( const std::vector<double>& D, const std::vector<double>& h, long int nDir,
                                   std::vector<double>& Out )
{
    long int ic, ia, in;
    if( nDir < 0 || (long int)D.size() < nDir*NComp || (long int)h.size() < nDir )
        return -1;
    for( ic=0; ic<Nc; ic++ )
        zc[ic] = aZ[xcx[ic]];
    for( ia=0; ia<Na; ia++ )
        za[ia] = aZ[xax[ia]];

    Out.assign( (size_t)( NComp*nDir ), 0. );
    std::vector<double> mc( (size_t)Nc ), ma( (size_t)Na ), mn( (size_t)Nn ), g0( (size_t)NComp ), g1( (size_t)NComp );
    std::vector<double> pB, pC;
    double I_ = 0., Is_ = 0., Ff_ = 0., Zf_ = 0., sumC_ = 0.;
    State<double> st{ mc.data(), ma.data(), mn.data(), I_, Is_, Ff_, Zf_, sumC_, pB, pC };
    auto fill = [&]( long int k, double hk ) {
        for( ic=0; ic<Nc; ic++ ) mc[(size_t)ic] = aM[xcx[ic]] + ( k < 0 ? 0. : hk * D[(size_t)( k*NComp + xcx[ic] )] );
        for( ia=0; ia<Na; ia++ ) ma[(size_t)ia] = aM[xax[ia]] + ( k < 0 ? 0. : hk * D[(size_t)( k*NComp + xax[ia] )] );
        for( in=0; in<Nn; in++ ) mn[(size_t)in] = aM[xnx[in]] + ( k < 0 ? 0. : hk * D[(size_t)( k*NComp + xnx[in] )] );
    };
    // a state that is not finite never reaches the pair calculation (some of its tables are set only for finite I)
    auto finiteState = [&]() {
        for( double v : mc ) if( !std::isfinite( v ) ) return false;
        for( double v : ma ) if( !std::isfinite( v ) ) return false;
        for( double v : mn ) if( !std::isfinite( v ) ) return false;
        return true; };
    fill( -1, 0. );
    if( !finiteState() )
        return -2;
    calcGammaT( st, g0.data() );
    for( long int k = 0; k < nDir; k++ )
    {
        const double hk = h[(size_t)k];
        if( !( hk > 0. ) )
            return -1;
        fill( k, hk );
        if( !finiteState() )
            return -2;
        calcGammaT( st, g1.data() );
        for( long int a = 0; a < NComp; a++ )
            Out[(size_t)( a*nDir + k )] = ( g1[(size_t)a] - g0[(size_t)a] ) / hk;
    }
    for( double v : Out ) if( !std::isfinite( v ) ) return -2;   // a result that is not finite is a failure
    return 0;
}


/// Exact directional derivatives of lnGamma in molality space, by forward-mode automatic differentiation.
/// Out[a*nDir+k] = sum_b (d lnGamma_a / d m_b) D[k*NComp+b]; the solvent row is for ln a(H2O).
/// The model reads the water amount only through the molalities, so D has no solvent entry.
long int TPitzer::MolalityDirectionalDerivatives( const std::vector<double>& D, long int nDir,
                                                  std::vector<double>& Out )
{
    using gems3k::Dual8;
    const long int nd = Dual8::size();
    long int ic, ia, in;

    if( nDir < 0 || (long int)D.size() < nDir*NComp )
        return -1;
    for( ic=0; ic<Nc; ic++ )
        zc[ic] = aZ[xcx[ic]];
    for( ia=0; ia<Na; ia++ )
        za[ia] = aZ[xax[ia]];

    // At zero ionic strength, a direction that adds ions has an infinite Debye-Hueckel slope: that is a failure
    {
        double I0 = 0.;
        for( ic=0; ic<Nc; ic++ ) I0 += zc[ic]*zc[ic]*aM[xcx[ic]];
        for( ia=0; ia<Na; ia++ ) I0 += za[ia]*za[ia]*aM[xax[ia]];
        if( I0 == 0. )
            for( long int k = 0; k < nDir; k++ )
            {
                double dI = 0.;
                for( ic=0; ic<Nc; ic++ ) dI += zc[ic]*zc[ic]*D[(size_t)( k*NComp + xcx[ic] )];
                for( ia=0; ia<Na; ia++ ) dI += za[ia]*za[ia]*D[(size_t)( k*NComp + xax[ia] )];
                if( dI > 0. )
                    return -2;
            }
    }

    Out.assign( (size_t)( NComp*nDir ), 0. );
    std::vector<Dual8> mc( (size_t)Nc ), ma( (size_t)Na ), mn( (size_t)Nn ), lnG( (size_t)NComp );
    std::vector<Dual8> pB, pC;
    Dual8 I_, Is_, Ff_, Zf_, sumC_;

    // Each pass gives up to nd directions
    for( long int k0 = 0; k0 < nDir; k0 += nd )
    {
        const long int kn = std::min( nd, nDir - k0 );
        auto seed = [&]( long int jj ) {
            Dual8 m( aM[jj] );
            for( long int k = 0; k < kn; k++ )
                m.d[(size_t)k] = D[(size_t)( ( k0 + k )*NComp + jj )];
            return m;
        };
        for( ic=0; ic<Nc; ic++ ) mc[(size_t)ic] = seed( xcx[ic] );
        for( ia=0; ia<Na; ia++ ) ma[(size_t)ia] = seed( xax[ia] );
        for( in=0; in<Nn; in++ ) mn[(size_t)in] = seed( xnx[in] );
        State<Dual8> st{ mc.data(), ma.data(), mn.data(), I_, Is_, Ff_, Zf_, sumC_, pB, pC };
        ecalcMemoD_.clear();
        calcGammaT( st, lnG.data() );
        for( long int a = 0; a < NComp; a++ )
            for( long int k = 0; k < kn; k++ )
                Out[(size_t)( a*nDir + k0 + k )] = lnG[(size_t)a].d[(size_t)k];
    }
    for( double v : Out ) if( !std::isfinite( v ) ) return -2;   // a result that is not finite is a failure
    return 0;
}


/// mean activity coefficient of KCl in binary system KCl-H2O at system ionic Strength
///	 	and temperature
double TPitzer::McInnes_KCl( )
{
    double gammaK, gammaKCl, ln_gammaK; // ln_gammaCl, gammaCl;
    double mK, mCl, mH, mOH;
    double term1, term2, term3, term4, term5, F_McInnes, term6; // term7, term8, term9, term10;
    double v, Z;

    double B0_KCl = McI_PT_array[0];
    double B1_KCl = McI_PT_array[1];
    double Cphi_KCl = McI_PT_array[2];
    double B0_KOH = McI_PT_array[3];
    double B1_KOH = McI_PT_array[4];
    double Cphi_KOH = McI_PT_array[5];
    //double B0_HCl = McI_PT_array[6];
    double B1_HCl = McI_PT_array[7];
    double Cphi_HCl = McI_PT_array[8];
    double Theta_KH = McI_PT_array[9];
    double Psi_KHCl = McI_PT_array[10];
//	double Theta_ClOH = McI_PT_array[11];
    double Psi_ClOHK = McI_PT_array[12];

    double C_KCl, C_KOH, C_HCl;
    double alp = 2.0;
    double B_KCl, B_KOH;//, B_HCl;
    double g;
    long int M, N, X;

    // Computation of C from Cphi parameters
    C_KCl = Cphi_KCl /2.;
    C_KOH = Cphi_KOH /2.;
    C_HCl = Cphi_HCl /2.;

    // Internal alpha parameter
    v = alp*sqrt(I);

    // Internal B parameters
    g = 2.*(1.-(1.+v)*exp(-v))/(v*v);
    B_KCl = B0_KCl + B1_KCl*g;
    B_KOH = B0_KOH + B1_KOH*g;
    //B_HCl = B0_HCl + B1_HCl*g;

    // Calculation of molalities from Ionic Strength of Solution (pH fixed at 7)
    mH = 1.0e-7;
    mOH = 1.0e-7;
    mK = I - mH;
    mCl = I - mH;
    Z = mH+mOH+mK+mCl;

    // F_Term
    term1 = -Aphi*( (Is/(1.+1.2*Is)) + 2.*log(1.+1.2*Is)/1.2);
    term2 =	mK*mCl*B1_KCl*get_gp(v)/I + mK*mOH*B1_KOH*get_gp(v)/I + mH*mCl*B1_HCl*get_gp(v)/I ;
    F_McInnes = term1 + term2;

    // activity coeficient of K+
    term3 = mCl*( 2.* B_KCl + Z * C_KCl ) +
    mOH*( 2.* B_KOH + Z * C_KOH );

    term4 = mH*(2.*Theta_KH + mCl*Psi_KHCl);  // + mOH*Psi_KHOH
    term5 = mCl * mOH * Psi_ClOHK;
    term6 = mK*mCl*C_KCl + mK*mOH*C_KOH + mH*mCl*C_HCl;
    ln_gammaK = F_McInnes + term3 + term4 + term5 + term6;
    gammaK	= exp(ln_gammaK);
    gammaKCl = gammaK;


    //Calculation of unscaled Pitzer Activity Coefficients
    Pitzer_calc_Gamma( );

    // Scaling of unscaled Pitzer activity coefficients according to McInnes convention

    // this should be changed to automatic retrieval of chlorine location instead of manual input
    long int Q;
    Q = 0;
    GammaMcI[Ns] = exp( lnGamma[Ns] );

    for( M=0; M<Nc; M++ )
    {
        GammaMcI[xcx[M]] = (exp( lnGamma[xcx[M]] )) * (pow ( ( (exp( lnGamma[xax[Q]] ))
                / gammaKCl ), zc[ M ]) );
    }

    for( X=0; X<Na; X++ )
    {
        GammaMcI[xax[X]] = (exp( lnGamma[xax[X]] )) * (pow ( ( (exp( lnGamma[xax[Q]] ))
                / gammaKCl ), za[ X ]) );
    }

    if( Nn > 0 )
        for( N=0; N<Nn; N++ )
            GammaMcI[xnx[N]] = exp( lnGamma[xnx[N]] );

    return 0;
}


/// Sum of the interaction terms of Gex/RT per kilogram of water, for the present parameter tables.
/// g1, g2: ionic strength functions of Bet1 and Bet2 for each cation-anion pair [Nc*Na]
double TPitzer::interactionSum( const std::vector<double>& g1, const std::vector<double>& g2 ) const
{
    long int c, a, n;
    double sum = 0.;

    for( const int ca : sp_.pairs )
    {
        c = ca / Na; a = ca % Na;
        const double B = Bet0[c][a] + Bet1[c][a]*g1[(size_t)ca] + Bet2[c][a]*g2[(size_t)ca];
        sum += pmc[c]*pma[a]*( 2.*B + Zfac*Cphi[c][a]/( 2.*sqrt( fabs( za[a]*zc[c] ) ) ) );
    }
    for( c=0; c<Nc; c++ )
        for( long int c1=c+1; c1<Nc; c1++ )
            sum += 2.*pmc[c]*pmc[c1]*Theta[c][c1];
    for( a=0; a<Na; a++ )
        for( long int a1=a+1; a1<Na; a1++ )
            sum += 2.*pma[a]*pma[a1]*Theta1[a][a1];
    for( a=0; a<Na; a++ )
        for( const auto& cc : sp_.psiCC[(size_t)a] )
            sum += pma[a]*pmc[cc.first]*pmc[cc.second]*Psi[cc.first][cc.second][a];
    for( c=0; c<Nc; c++ )
        for( const auto& aa : sp_.psi1AA[(size_t)c] )
            sum += pmc[c]*pma[aa.first]*pma[aa.second]*Psi1[aa.first][aa.second][c];
    for( n=0; n<Nn; n++ )
    {
        for( c=0; c<Nc; c++ )
            sum += 2.*pmn[n]*pmc[c]*Lam[n][c];
        for( a=0; a<Na; a++ )
            sum += 2.*pmn[n]*pma[a]*Lam1[n][a];
    }
    for( const auto& p2 : sp_.lam2 )
        sum += ( p2.first == p2.second ? 1. : 2. )*pmn[p2.first]*pmn[p2.second]*Lam2[(size_t)( p2.first*Nn + p2.second )];
    for( const auto& t : sp_.zeta )
        sum += pmn[t[0]]*pmc[t[1]]*pma[t[2]]*Zeta[t[0]][t[1]][t[2]];
    for( const auto& t : sp_.etaU )
        sum += pmn[t[2]]*pmc[t[0]]*pmc[t[1]]*Eta[t[0]][t[1]][t[2]];
    for( const auto& t : sp_.eta1U )
        sum += pmn[t[2]]*pma[t[0]]*pma[t[1]]*Eta1[t[0]][t[1]][t[2]];
    return sum;
}


/// Bulk excess properties per kilogram of water, from the Pitzer equation for the excess Gibbs energy.
/// The activity coefficients and the osmotic coefficient are derivatives of the same equation.
/// Uses the molalities of the last MixMod() call.
long int TPitzer::ExcessProp( double *Zex )
{
    using D1 = gems3k::DualN<1>;
    long int c, a;
    double alp, alp1;

    Is = IonicStr( I );
    Zfac = Z_Term();

    // Electrostatic part of Gex/RT, and its first and second derivative on Aphi
    double el, elA, elAA = 0.;
    elA = -4.*I/1.2*log( 1.+1.2*Is );
    el = Aphi*elA;
    // Mixing of ions with the same sign and different charge: it depends on the total molality of each charge
    auto addMixing = [&]( const double* m, const double* z, long int n )
    {
        std::map<double, double> mz;
        for( long int i=0; i<n; i++ )
            mz[z[i]] += m[i];
        for( auto p = mz.begin(); p != mz.end(); ++p )
            for( auto q = std::next( p ); q != mz.end(); ++q )
            {
                D1 Ii( I ), E, Ep;   // E-theta, its derivative on I, and one more derivative of each
                Ii.d[0] = 1.;
                EcalcRawT<D1>( p->first, q->first, Ii, Aphi, E, Ep );
                const double mm = 2.*p->second*q->second;
                // I*E depends on Aphi*sqrt(I) only: this gives the derivatives on Aphi from those on I
                const double EA = 2.*( E.v + I*Ep.v )/Aphi;
                const double EAA = EA/Aphi + 4.*I/( Aphi*Aphi )*( 2.*Ep.v + I*Ep.d[0] );
                el += mm*E.v;
                elA += mm*EA;
                elAA += mm*EAA;
            }
    };
    addMixing( pmc, zc, Nc );
    addMixing( pma, za, Na );

    // Ionic strength functions of the cation-anion pairs, and their first and second derivative on alpha
    const size_t np = (size_t)( Nc*Na );
    std::vector<double> g1( np ), g2( np ), g1a( np ), g2a( np ), g1aa( np ), g2aa( np );
    auto gAndDerivatives = [&]( double al, double& g, double& ga, double& gaa )
    {
        const double u = al*Is;
        g = get_g( u );
        if( u < 0.5 )   // the formulas below lose digits at small u: sum of 2*(k+1)/(k+2)! * (-u)^k instead
        {
            double ck = 1., uk = 1., gu = 0., guu = 0.;   // ck: coefficient of u^k; uk: u^(k-1)
            for( int k=1; k<=16; k++ )
            {
                ck *= -( k+1. )/( k*( k+2. ) );
                gu += k*ck*uk;
                guu -= k*( k+2. )/( k+3. )*ck*uk;
                uk *= u;
            }
            ga = Is*gu;
            gaa = Is*Is*guu;
            return;
        }
        const double e = 2.*exp( -u ), gu = ( e - 2.*g )/u;    // dg/du
        ga = Is*gu;
        gaa = Is*Is*( ( 2.*g - e )/( u*u ) - ( e + 2.*gu )/u );
    };
    for( c=0; c<Nc; c++ )
        for( a=0; a<Na; a++ )
        {
            getAlp( c, a, alp, alp1 );
            if( !essentiallyEqual( Alp1[c][a], 0.0 ) )
                alp = Alp1[c][a];
            if( !essentiallyEqual( Alp2[c][a], 0.0 ) )
                alp1 = Alp2[c][a];
            const size_t ca = (size_t)( c*Na+a );
            gAndDerivatives( alp, g1[ca], g1a[ca], g1aa[ca] );
            gAndDerivatives( alp1, g2[ca], g2a[ca], g2aa[ca] );
        }

    // Interaction part and its temperature derivatives: the sum is linear in the parameters
    const double in0 = interactionSum( g1, g2 );
    double in1, in2;
    // An alpha parameter with temperature coefficients also changes g1 or g2 with temperature. Then more terms are needed:
    // B1*g1(alpha) gives B1*g1a*alpha' in the first derivative, and 2*B1'*g1a*alpha' + B1*( g1aa*alpha'^2 + g1a*alpha'' ) in the second.
    // Without an alpha parameter, Alp1 and Alp2 are 0 in all passes.
    auto pairSum = [&]( const std::vector<double>& b1, const std::vector<double>& f1, const std::vector<double>& b2, const std::vector<double>& f2 )
    {
        double sum = 0.;
        for( long int ca=0; ca<Nc*Na; ca++ )   // all pairs: a parameter can be 0 at this temperature and still change with it
            sum += 2.*pmc[ca/Na]*pma[ca%Na]*( b1[(size_t)ca]*f1[(size_t)ca] + b2[(size_t)ca]*f2[(size_t)ca] );
        return sum;
    };
    auto table = [&]( double** t )
    {
        std::vector<double> v( np );
        for( long int i=0; i<Nc; i++ )
            for( long int k=0; k<Na; k++ )
                v[(size_t)( i*Na+k )] = t[i][k];
        return v;
    };
    const std::vector<double> b1 = table( Bet1 ), b2 = table( Bet2 );
    PTcalc( 1 );
    in1 = interactionSum( g1, g2 );
    const std::vector<double> b1T = table( Bet1 ), b2T = table( Bet2 ), a1T = table( Alp1 ), a2T = table( Alp2 );
    PTcalc( 2 );
    in2 = interactionSum( g1, g2 );
    const std::vector<double> a1TT = table( Alp1 ), a2TT = table( Alp2 );
    PTcalc( 0 );   // the parameter values again
    auto isSet = []( double v ) { return v != 0.; };
    if( std::any_of( a1T.begin(), a1T.end(), isSet ) || std::any_of( a2T.begin(), a2T.end(), isSet )
        || std::any_of( a1TT.begin(), a1TT.end(), isSet ) || std::any_of( a2TT.begin(), a2TT.end(), isSet ) )
    {
        std::vector<double> d1( np ), d2( np ), dd1( np ), dd2( np );
        for( size_t i=0; i<np; i++ )
        {
            d1[i] = g1a[i]*a1T[i];
            d2[i] = g2a[i]*a2T[i];
            dd1[i] = g1aa[i]*a1T[i]*a1T[i] + g1a[i]*a1TT[i];
            dd2[i] = g2aa[i]*a2T[i]*a2T[i] + g2a[i]*a2TT[i];
        }
        in1 += pairSum( b1, d1, b2, d2 );
        in2 += 2.*pairSum( b1T, d1, b2T, d2 ) + pairSum( b1, dd1, b2, dd2 );
    }

    const double dAphidP = 0.5*Aphi*( RhoW[3]/RhoW[0] - 3.*EpsW[3]/EpsW[0] );
    const double h = in0 + el;                        // Gex/RT
    const double hT = in1 + elA*dAphidT;
    const double hTT = in2 + elA*d2AphidT2 + elAA*dAphidT*dAphidT;

    Gex = R_CONST*Tk*h;
    Sex = -R_CONST*( h + Tk*hT );
    Hex = Gex + Tk*Sex;
    CPex = -R_CONST*Tk*( 2.*hT + Tk*hTT );
    Vex = R_CONST*Tk*elA*dAphidP;                     // only Aphi depends on pressure
    Aex = Gex - Vex*Pbar;
    Uex = Hex - Vex*Pbar;

    Zex[0] = Gex;
    Zex[1] = Hex;
    Zex[2] = Sex;
    Zex[3] = CPex;
    Zex[4] = Vex;
    Zex[5] = Aex;
    Zex[6] = Uex;
    return 0;
}





//=============================================================================================
// Extended universal quasi-chemical (EUNIQUAC) model for aqueous electrolyte solutions
// References: Nicolaisen et al. (1993), Thomsen et al. (1996), Thomsen (2005)
// (c) TW/FH February 2009
//=============================================================================================


// Generic constructor for the TEUNIQUAC class
TEUNIQUAC::TEUNIQUAC( SolutionData *sd, double *arM, double *arZ, double *dW, double *eW ):
                TSolMod( sd )
{
    alloc_internal();
    z = arZ;
    m = arM;
    RhoW = dW;
    EpsW = eW;
}


TEUNIQUAC::~TEUNIQUAC()
{
    free_internal();
}


void TEUNIQUAC::alloc_internal()
{
    R = new double [NComp];
    Q = new double [NComp];
    Phi = new double [NComp];
    Theta = new double [NComp];
    U = new double *[NComp];
    dU = new double *[NComp];
    d2U = new double *[NComp];
    Psi = new double *[NComp];
    dPsi = new double *[NComp];
    d2Psi = new double *[NComp];

    for (long int j=0; j<NComp; j++)
    {
        U[j] = new double [NComp];
        dU[j] = new double [NComp];
        d2U[j] = new double [NComp];
        Psi[j] = new double [NComp];
        dPsi[j] = new double [NComp];
        d2Psi[j] = new double [NComp];
    }
}


void TEUNIQUAC::free_internal()
{
    for (long int j=0; j<NComp; j++)
    {
        delete[]U[j];
        delete[]dU[j];
        delete[]d2U[j];
        delete[]Psi[j];
        delete[]dPsi[j];
        delete[]d2Psi[j];
    }
    delete[]R;
    delete[]Q;
    delete[]Phi;
    delete[]Theta;
    delete[]U;
    delete[]dU;
    delete[]d2U;
    delete[]Psi;
    delete[]dPsi;
    delete[]d2Psi;
}


///  Calculates T,P corrected binary interaction parameters
long int TEUNIQUAC::PTparam()
{
    long int j, i, ip, i1, i2;
    double u0, u1, u, du, d2u, psi, dpsi, d2psi, v, dv;
    double c, alp, bet, dal, rho, eps, dedt, d2edt2, dedp;

    if ( NPcoef < 2 || NPar < 1 || NP_DC < 2 )
       return 1;

    // read and transfer species-dependent parameters
    for (j=0; j<NComp; j++)
    {
        R[j] = aDCc[NP_DC*j];   // volume parameter r
        Q[j] = aDCc[NP_DC*j+1];   // surface parameter q
    }

    // fill internal arrays of interaction parameters with standard value
    for (j=0; j<NComp; j++)
    {
        for (i=0; i<NComp; i++)
        {
            U[j][i] = 0.0;
            dU[j][i] = 0.0;
            d2U[j][i] = 0.0;
            Psi[j][i] = 1.0;
            dPsi[j][i] = 0.0;
            d2Psi[j][i] = 0.0;
        }
    }

    // read and convert interaction energies (uji) that have non-standard value
    for (ip=0; ip<NPar; ip++)
    {
        i1 = aIPx[MaxOrd*ip];
        i2 = aIPx[MaxOrd*ip+1];
        u0 = aIPc[NPcoef*ip+0];
        u1 = aIPc[NPcoef*ip+1];
        u = u0 + u1*(Tk-298.15);
        du = u1;
        d2u = 0.0;
        U[i1][i2] = u;
        dU[i1][i2] = du;
        d2U[i1][i2] = d2u;
        U[i2][i1] = u;
        dU[i2][i1] = du;
        d2U[i2][i1] = d2u;   // uij identical to uji
    }

    // calculate Psi and its partial derivatives
    for (j=0; j<NComp; j++)
    {
        for (i=0; i<NComp; i++)
        {
            psi = exp( -(U[j][i]-U[i][i])/Tk );
            v = (U[j][i]-U[i][i])/pow(Tk,2.) - (dU[j][i]-dU[i][i])/Tk;
            dv = (-2.)*(U[j][i]-U[i][i])/pow(Tk,3.) + 2.*(dU[j][i]-dU[i][i])/pow(Tk,2.)
                    - (d2U[j][i]-d2U[i][i])/Tk;
            dpsi = psi * v;
            d2psi = dpsi*v + psi*dv;
            Psi[j][i] = psi;
            dPsi[j][i] = dpsi;
            d2Psi[j][i] = d2psi;
        }
    }

    // read and convert rho and eps (check density units)
    c = (1.3287e+5);
    rho = RhoW[0]*1000.;
    alp = - 1./rho*RhoW[1]*1000.;
    dal = pow(alp,2.) - 1./rho*RhoW[2];
    bet = 1./rho*RhoW[3]*1000.;
    eps = EpsW[0];
    dedt = 1./eps*EpsW[1];
    d2edt2 = - 1./pow(eps,2.)*pow(EpsW[1],2.) + 1./eps*EpsW[2];
    dedp = 1./eps*EpsW[3];

    // calculate A term of Debye-Huckel equation (and derivatives)
    A = c*sqrt(rho)/pow((eps*Tk),1.5);
    dAdT = - 3./2.*A*( dedt + 1./Tk + alp/3. );
    d2AdT2 = 1./A*pow(dAdT,2.) - 3./2.*A*( d2edt2 - 1/pow(Tk,2.) + 1/3.*dal );
    dAdP = 1./2.*A*( bet - 3.*dedp);

    // approximation valid only for temperatures below 200 deg. C and Psat
    A = 1.131 + (1.335e-3)*(Tk-273.15) + (1.164e-5)*pow( (Tk-273.15), 2.);
    dAdT = (1.335e-3) + 2.*(1.164e-5)*(Tk-273.15);
    d2AdT2 = 2.*(1.164e-5);
    dAdP = 0.;

    ErrorIf( fabs(A) < 1e-9, "EUNIQUAC model",
            "Error: DH parameter A was not calculated - no values of RhoW and EpsW !" );

    return 0;
}


/// Calculates activity coefficients
long int TEUNIQUAC::MixMod()
{
    long int j, i, l, k, w;
    double Mw, /*Xw,*/ b, RR, QQ, K, L, M, gamDH, gamC, gamR, lnGam;//, Gam;
    b = 1.5; Mw = (MwH2O/1000.);

    // get index of water (assumes water is last species in phase)
    w = NComp - 1;
    //Xw = x[w];

    // calculation of ionic strength
    IonicStrength();

    // calculation of Phi and Theta terms
    for (j=0; j<NComp; j++)
    {
        RR = 0.0;
        QQ = 0.0;
        for (i=0; i<NComp; i++)
        {
            RR += x[i]*R[i];
            QQ += x[i]*Q[i];
        }
        Phi[j] = x[j]*R[j]/RR;
        Theta[j] = x[j]*Q[j]/QQ;
    }

    // loop over species
    for (j=0; j<NComp; j++)
    {
        // species other than water solvent
        if (j < w)
        {
            K = 0.0;
            L = 0.0;
            for (k=0; k<NComp; k++)
            {
                M = 0.0;
                for (l=0; l<NComp; l++)
                {
                    M += Theta[l]*Psi[l][k];
                }

                K += Theta[k]*Psi[k][j];
                L += Theta[k]*Psi[j][k]/M;
            }

            gamDH = - pow(z[j],2.)*A*sqrt(IS)/(1.+b*sqrt(IS));
            gamC = log(Phi[j]/x[j]) - Phi[j]/x[j] - log(R[j]/R[w]) + R[j]/R[w]
                    - 5.0*Q[j] * ( log(Phi[j]/Theta[j]) - Phi[j]/Theta[j]
                    - log(R[j]*Q[w]/(R[w]*Q[j])) + R[j]*Q[w]/(R[w]*Q[j]) );
            gamR = Q[j] * ( - log(K) - L + log(Psi[w][j]) + Psi[j][w] );
            lnGam = gamDH + gamC + gamR;

            // convert activity coefficient to molality scale
            lnGam = lnGam + log(x[w]);
            lnGamma[j] = lnGam;

            // write debug results
            //Gam = exp(lnGam);
            gammaDH[j] = gamDH;
            gammaC[j] = gamC;
            gammaR[j] = gamR;

        }

        // water solvent
        else
        {
            K = 0.0;
            L = 0.0;
            for (k=0; k<NComp; k++)
            {
                M = 0.0;
                for (l=0; l<NComp; l++)
                {
                    M += Theta[l]*Psi[l][k];
                }

                K += Theta[k]*Psi[k][j];
                L += Theta[k]*Psi[j][k]/M;
            }

            gamDH = Mw*2.*A/pow(b,3.) * ( 1. + b*sqrt(IS) - 1./(1.+b*sqrt(IS)) - 2*log(1.+b*sqrt(IS)) );
            gamC = log(Phi[j]/x[j]) + 1. - Phi[j]/x[j] - 5.0*Q[j] * ( log(Phi[j]/Theta[j]) + 1. - Phi[j]/Theta[j] );
            gamR = Q[j] * (1. - log(K) - L );
            lnGam = gamDH + gamC + gamR;
            lnGamma[j] = lnGam;

            // write debug results
            //Gam = exp(lnGam);
            gammaDH[j]=gamDH;
            gammaC[j] = gamC;
            gammaR[j] = gamR;
        }
    }

    return 0;
}


long int TEUNIQUAC::ExcessProp( double *Zex )
{
    long int j, i, w;
    double Mw, /*Xw,*/ b, phiti, phthi, RR, QQ, N, TPI, tpx, TPX,
                dtpx, DTPX, con;
    double gDH, gCI, gRI, gCX, gRX, dg, d2g, dgRI, d2gRI,
                dgRX, d2gRX, dgDH, d2gDH, dgDHdP;
    b = 1.5; Mw = (MwH2O/1000.);

    // get index of water (assumes water is last species in phase)
    w = NComp - 1;
   // Xw = x[w];

    // calculation of ionic strength
    IonicStrength();

    // calculation of Phi and Theta terms
    for (j=0; j<NComp; j++)
    {
        RR = 0.0;
        QQ = 0.0;
        for (i=0; i<NComp; i++)
        {
            RR += x[i]*R[i];
            QQ += x[i]*Q[i];
        }
        Phi[j] = x[j]*R[j]/RR;
        Theta[j] = x[j]*Q[j]/QQ;
    }

    // calculation of bulk phase excess properties
    Gex = 0.0; Hex = 0.0; Sex = 0.0; CPex = 0.0; Vex = 0.0;

    // infinite dilution part
    gCI = 0.; gRI = 0.; dgRI = 0.; d2gRI = 0.;

    for (j=0; j<NComp; j++) // loop over species
    {
        if (j == w)
        {
            gCI += 0.;
            gRI += 0.;
            dgRI += 0.;
            d2gRI += 0.;
        }

        else
        {
            phiti = R[j]/R[w];
            phthi = R[j]*Q[w]/(Q[j]*R[w]);
            gCI += x[j]*( 1.0 + log(phiti) - phiti - 5.*Q[j]*(1.+log(phthi)-phthi) );
            gRI += x[j]*Q[j]*(1.-log(Psi[w][j])-Psi[j][w]);
            dgRI += - x[j]*Q[j]*( pow(Psi[w][j],(-1.))*dPsi[w][j] + dPsi[j][w] ) ;
            d2gRI += x[j]*Q[j]*( pow(Psi[w][j],(-2.))*dPsi[w][j]*dPsi[w][j]
                       - pow(Psi[w][j],(-1.))*d2Psi[w][j] - d2Psi[j][w] );
        }
    }

    // combinatorial and residual part
    gCX = 0.; gRX = 0.; dgRX = 0.; d2gRX = 0.;

    for (j=0; j<NComp; j++)  // loop over species
    {
        N = 0.0;
        TPI = 0.0;
        tpx = 0.0;
        TPX = 0.0;
        dtpx = 0.0;
        DTPX = 0.0;

        for (i=0; i<NComp; i++)
        {
            N += Theta[i]*Psi[i][j];
            tpx += Theta[i]*dPsi[i][j];
            dtpx += Theta[i]*d2Psi[i][j];
        }

        TPI = 1./N;
        TPX = tpx*TPI;
        DTPX = - TPX*TPX + dtpx*TPI;
        gCX += x[j]*log(Phi[j]/x[j]) - 5.0*(Q[j]*x[j]*log(Phi[j]/Theta[j]));
        gRX += ( - x[j]*Q[j]*log(N) );
        dgRX += x[j]*Q[j]*TPX;
        d2gRX += x[j]*Q[j]*DTPX;
    }

    // DH part
    con = - x[w]*Mw*4./pow(b,3.) * ( log(1.+b*sqrt(IS)) - b*sqrt(IS) + 0.5*pow(b,2.)*IS );
    gDH = con*A;
    dgDH = - con*dAdT;
    d2gDH = - con*d2AdT2;
    dgDHdP = con*dAdP;

    // increment thermodynamic properties
    dg = ( dgDH + dgRX + dgRI );
    d2g = ( d2gDH + d2gRX + d2gRI );
    Gex = ( gDH + gRX + gCX - gRI - gCI ) * R_CONST * Tk;
    Hex = dg * pow(Tk,2.) * R_CONST;
    CPex = ( 2.*Tk*dg + pow(Tk,2.)*d2g ) * R_CONST;
    Sex = (Hex-Gex)/Tk;
    Vex = dgDHdP;
    Aex = Gex - Vex*Pbar;
    Uex = Hex - Vex*Pbar;

    // assigments (excess properties)
    Zex[0] = Gex;
    Zex[1] = Hex;
    Zex[2] = Sex;
    Zex[3] = CPex;
    Zex[4] = Vex;
    Zex[5] = Aex;
    Zex[6] = Uex;

    return 0;
}


/// calculates ideal mixing properties
long int TEUNIQUAC::IdealProp( double *Zid )
{
    long int j;
    double si;
    si = 0.0;
    for (j=0; j<NComp; j++)
    {
        if ( x[j] > 1.0e-32 )
            si += x[j]*log(x[j]);
    }
    Hid = 0.0;
    CPid = 0.0;
    Vid = 0.0;
    Sid = (-1.)*R_CONST*si;
    Gid = Hid - Sid*Tk;
    Aid = Gid - Vid*Pbar;
    Uid = Hid - Vid*Pbar;

    // assignments (ideal mixing properties)
    Zid[0] = Gid;
    Zid[1] = Hid;
    Zid[2] = Sid;
    Zid[3] = CPid;
    Zid[4] = Vid;
    Zid[5] = Aid;
    Zid[6] = Uid;

    return 0;
}


/// Calculate ionic strength
long int TEUNIQUAC::IonicStrength()
{
    long int j;
    double Mw, Xw;
    IS = 0.0; Mw = (MwH2O/1000.);
    Xw = x[NComp-1];

    for (j=0; j<(NComp-1); j++)
    {
        IS += 0.5*x[j]*pow(z[j],2.)/(Xw*Mw);
    }

    return 0;
}


/// Output of test results into text file (standalone variant only)
void TEUNIQUAC::Euniquac_test_out( const char *path )
{
    long int ii;//, c, a, n;

    // const ios::open_mode OFSMODE = ios::out  ios::app;
    ofstream ff(GemsSettings::with_directory(path), ios::app );
    ErrorIf( !ff.good() , path, "Fileopen error");

    ff << endl << "Vector of interaction parameters corrected to T,P of interest" << endl;
    for( ii=0; ii<NPar; ii++ )
        ff << aIP[ii] << "  ";

    ff << endl << "Debye-Huckel contribution to Activity Coefficients" << endl;
    for( ii=0; ii<NComp; ii++ )
        ff << gammaDH[ii] << "  ";

    ff << endl << "Contribution of Combinatorial Term to Activity Coefficients" << endl;
    for( ii=0; ii<NComp; ii++ )
        ff << gammaC[ii] << "  ";

    ff << endl << "Contribution of Residual Term to Activity Coefficients" << endl;
    for( ii=0; ii<NComp; ii++ )
        ff << gammaR[ii] << "  ";

    ff << endl << "ln activity coefficients of end members" << endl;
    for( ii=0; ii<NComp; ii++ )
        ff << lnGamma[ii] << "  ";

    ff << endl << "Activity coefficients of end members" << endl;
    for( ii=0; ii<NComp; ii++ )
        ff << exp(lnGamma[ii]) << "  ";
    ff << endl;
}


//--------------------- End of s_solmod5.cpp ---------------------------
