//-------------------------------------------------------------------
/// \file ipm_system_checks.cpp
/// Checks of the loaded chemical system: species entered twice, and solid solutions
/// that are copies of one another.
//
//
// Copyright (c) 1992-2012  D.Kulik, S.Dmitrieva, K.Chudnenko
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
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU Lesser General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with GEMS3K code. If not, see <http://www.gnu.org/licenses/>.
//-------------------------------------------------------------------
//
#include "ms_multi.h"
#include "v_service.h"
#include <set>
#include <algorithm>
#include <map>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

// ExcludeRedundantDCs: a species entered twice is removed from the solve.
//
// Redundant means thermodynamically indistinguishable: identical stoichiometry (all N rows,
// charge included), identical DC class code, and identical standard properties at the current
// T,P (G0 including DQF terms, H0, S0, Cp0, molar volume), in one of two placements:
//  (a) twice in the same multi-component phase - the pair behaves as one species with G0
//      lowered by RT ln 2, so the duplicate changes the answer;
//  (b) as two single-species phases - their amounts are interchangeable and only the sum is
//      determined.
// Not redundant: same formula with different properties (polymorphs); two multi-component
// phases with identical member lists (that is how a miscibility gap is modelled); species of a
// multi-site phase; species of sorption / polyelectrolyte phases; a copy whose end-member (DMc)
// coefficients differ or that appears in the interaction-parameter index (IPx); the solvent.
// A pair with user metastability limits on either copy (DLL > 0 or DUL < 1e6) is reported but
// not changed.
// Removal uses the kinetic-exclusion path: for this call only, every copy after the first gets
// DLL = DUL = 0 with RLC = BOTH_LIM, and any starting amount moves to the kept copy. The caller's
// DATABR dll/dul are never written; RestoreRedundantDCs() restores pm.DLL/DUL/RLC after the
// solve. Warns once per distinct finding per process; a DECIDE record on every call.
std::vector<TMultiBase::RedundantDCHold> TMultiBase::ExcludeRedundantDCs()
{
    std::vector<RedundantDCHold> held;
    const long int N = pm.N, L = pm.L, FI = pm.FI, FIs = pm.FIs;
    if( N < 1 || L < 2 || FI < 1 || !pm.A || !pm.L1 || !pm.G0 || !pm.DCC || !pm.PHC
        || !pm.DUL || !pm.DLL || !pm.RLC )
        return held;

    auto same = []( double a, double b ) {
        return fabs( a - b ) <= 1e-12 * std::max( { fabs( a ), fabs( b ), 1. } );
    };
    auto identical = [&]( long int j1, long int j2 ) {
        if( pm.DCC[j1] != pm.DCC[j2] ) return false;
        // cheap first test: most pairs already differ in G0 by more than any tolerance of same()
        if( fabs( pm.G0[j1] - pm.G0[j2] ) > 1e-12 * ( fabs( pm.G0[j1] ) + fabs( pm.G0[j2] ) + 1. ) ) return false;
        for( long int i = 0; i < N; i++ )
            if( pm.A[i + j1*N] != pm.A[i + j2*N] ) return false;
        if( !same( pm.G0[j1], pm.G0[j2] ) ) return false;
        if( pm.H0 && !same( pm.H0[j1], pm.H0[j2] ) ) return false;
        if( pm.S0 && !same( pm.S0[j1], pm.S0[j2] ) ) return false;
        if( pm.Cp0 && !same( pm.Cp0[j1], pm.Cp0[j2] ) ) return false;
        if( pm.Vol && !same( pm.Vol[j1], pm.Vol[j2] ) ) return false;
        return true;
    };
    auto freeBounds = [&]( long int j ) { return !( pm.DLL[j] > 0. ) && !( pm.DUL[j] < 1e6 ); };
    // both feed comma-joined DECIDE payloads - see trace_safe_name()
    auto dcName = [&]( long int j ) {
        return trace_safe_name( char_array_to_string( pm.SM[j], MAXDCNAME ) );
    };
    auto phName = [&]( long int k ) {
        return trace_safe_name( char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) );
    };

    std::vector<long int> jb( (size_t)FI + 1, 0 );
    for( long int k = 0; k < FI; k++ ) jb[(size_t)k+1] = jb[(size_t)k] + pm.L1[k];

    std::vector<char> removed( (size_t)L, 0 );
    std::string report, reportKept;
    // kKeep/kDrop are the phases of keep/drop (equal for an in-phase pair); why = the keep rule that decided.
    auto hold = [&]( long int keep, long int drop, const char* kind, long int kKeep, long int kDrop, const char* why ) {
        if( !( freeBounds( keep ) && freeBounds( drop ) ) )
        {
            reportKept += fmt::format( "{}{}:{}={}({})", reportKept.empty() ? "" : ",", kind,
                                       dcName( keep ), dcName( drop ), kKeep == kDrop ? phName( kKeep ) : phName( kKeep ) + "/" + phName( kDrop ) );
            return;
        }
        removed[(size_t)drop] = 1;
        held.push_back( { drop, pm.RLC[drop], pm.DLL[drop], pm.DUL[drop] } );
        if( pm.X ) { pm.X[keep] += pm.X[drop]; pm.X[drop] = 0.; }
        if( pm.Y ) { pm.Y[keep] += pm.Y[drop]; pm.Y[drop] = 0.; }
        pm.DLL[drop] = 0.; pm.DUL[drop] = 0.; pm.RLC[drop] = BOTH_LIM;
        report += fmt::format( "{}{}:{}>{}({}{})", report.empty() ? "" : ",", kind, dcName( drop ), dcName( keep ),
                               kKeep == kDrop ? phName( kKeep ) : phName( kDrop ) + ">" + phName( kKeep ),
                               why && *why ? std::string( ",kept:" ) + why : std::string() );
    };
    // Suspicious: same class, stoichiometry and G0 at this T,P, but another standard property
    // differs. Not interchangeable, so nothing is removed; reported only.
    std::string reportSuspicious;
    auto suspicious = [&]( long int j1, long int j2 ) {
        if( pm.DCC[j1] != pm.DCC[j2] ) return false;
        if( fabs( pm.G0[j1] - pm.G0[j2] ) > 1e-12 * ( fabs( pm.G0[j1] ) + fabs( pm.G0[j2] ) + 1. ) ) return false;
        if( !same( pm.G0[j1], pm.G0[j2] ) ) return false;
        for( long int i = 0; i < N; i++ )
            if( pm.A[i + j1*N] != pm.A[i + j2*N] ) return false;
        return true;   // caller has already found identical() false
    };

    // (a) within one multi-component phase. Offsets into IPx/DMc exactly as
    // CalculateActivityCoefficients() walks them (single-species non-gas phases carry none).
    long int ipe = 0, jde = 0;
    for( long int k = 0; k < FIs && k < FI; k++ )
    {
        const long int b = jb[(size_t)k], e = jb[(size_t)k+1], n1 = pm.L1[k];
        if( n1 == 1 && !( pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_PLASMA || pm.PHC[k] == PH_FLUID ) )
            continue;
        const long int nPar = pm.LsMod ? pm.LsMod[k*3] : 0, maxOrd = pm.LsMod ? pm.LsMod[k*3+1] : 0;
        const long int perDC = pm.LsMdc ? pm.LsMdc[k*3] : 0, nSub = pm.LsMdc ? pm.LsMdc[k*3+1] : 0;
        const long int ipb = ipe, jdb = jde;
        ipe += nPar * maxOrd;
        jde += perDC * n1;
        if( n1 < 2 || nSub > 0 || pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL )
            continue;
        std::vector<char> inIPx( (size_t)n1, 0 );
        if( pm.IPx )
            for( long int t = 0; t < nPar * maxOrd; t++ )
            {
                const long int m = pm.IPx[ipb + t];
                if( m >= 0 && m < n1 ) inIPx[(size_t)m] = 1;
            }
        // Only species with close G0 can be identical (see the pure phases below).
        std::vector<std::pair<double, long int>> phG0;
        for( long int j = b; j < e; j++ )
            if( std::isfinite( pm.G0[j] ) ) phG0.emplace_back( pm.G0[j], j );
        std::sort( phG0.begin(), phG0.end() );
        std::vector<long int> nearJ;
        for( long int j2 = b + 1; j2 < e; j2++ )
        {
            if( removed[(size_t)j2] || j2 == pm.LO || inIPx[(size_t)(j2 - b)] ) continue;
            nearJ.clear();
            if( std::isfinite( pm.G0[j2] ) )
            {
                const double g2 = pm.G0[j2], w = 2e-12 * ( 2. * fabs( g2 ) + 1. );
                auto it = std::lower_bound( phG0.begin(), phG0.end(), std::make_pair( g2 - w, (long int)-1 ) );
                for( ; it != phG0.end() && it->first <= g2 + w; ++it )
                    if( it->second < j2 ) nearJ.push_back( it->second );
                std::sort( nearJ.begin(), nearJ.end() );
            }
            for( long int j1 : nearJ )
            {
                if( removed[(size_t)j1] || j1 == pm.LO || inIPx[(size_t)(j1 - b)] || !identical( j1, j2 ) ) continue;
                bool sameDMc = true;
                if( pm.DMc )
                    for( long int c = 0; c < perDC && sameDMc; c++ )
                        sameDMc = pm.DMc[jdb + (j1 - b)*perDC + c] == pm.DMc[jdb + (j2 - b)*perDC + c];
                if( !sameDMc ) continue;
                hold( j1, j2, "inphase", k, k, "" );
                break;
            }
        }
    }

    // (b) single-species phases of the same class. Which copy to keep:
    //   1. "pure":   a pure phase (k >= FIs) over a single-species solution phase (k < FIs);
    //   2. "name":   otherwise the phase whose name the species symbol abbreviates (letters in
    //                order, first letter matching, case-insensitive: "Brc" -> Brucite);
    //   3. "first":  otherwise the first listed.
    auto abbreviates = []( const std::string& sym, const std::string& name ) {
        if( sym.empty() || name.empty() || tolower( (unsigned char)sym[0] ) != tolower( (unsigned char)name[0] ) )
            return false;
        size_t q = 0;
        for( char c : name )
            if( q < sym.size() && tolower( (unsigned char)c ) == tolower( (unsigned char)sym[q] ) ) q++;
        return q == sym.size();
    };
    // A pair can only be identical or suspicious when the G0 values are close, so only such pairs are compared.
    // The phases are sorted by G0; the window is wider than the G0 test of identical() and suspicious().
    std::vector<std::pair<double, long int>> byG0;
    for( long int k = 0; k < FI; k++ )
        if( pm.L1[k] == 1 && pm.PHC[k] != PH_SORPTION && pm.PHC[k] != PH_POLYEL
            && !( k < FIs && pm.LsMdc && pm.LsMdc[k*3] > 0 ) && std::isfinite( pm.G0[jb[(size_t)k]] ) )
            byG0.emplace_back( pm.G0[jb[(size_t)k]], k );
    std::sort( byG0.begin(), byG0.end() );
    std::vector<long int> closeSet;
    for( long int k2 = 1; k2 < FI; k2++ )
    {
        if( pm.L1[k2] != 1 || pm.PHC[k2] == PH_SORPTION || pm.PHC[k2] == PH_POLYEL ) continue;
        const long int j2 = jb[(size_t)k2];
        if( removed[(size_t)j2] || ( k2 < FIs && pm.LsMdc && pm.LsMdc[k2*3] > 0 ) ) continue;
        closeSet.clear();
        if( std::isfinite( pm.G0[j2] ) )
        {
            const double g2 = pm.G0[j2], w = 2e-12 * ( 2. * fabs( g2 ) + 1. );
            auto it = std::lower_bound( byG0.begin(), byG0.end(), std::make_pair( g2 - w, (long int)-1 ) );
            for( ; it != byG0.end() && it->first <= g2 + w; ++it )
                if( it->second < k2 ) closeSet.push_back( it->second );
            std::sort( closeSet.begin(), closeSet.end() );
        }
        for( long int k1 : closeSet )
        {
            if( pm.L1[k1] != 1 || pm.PHC[k1] != pm.PHC[k2] ) continue;
            const long int j1 = jb[(size_t)k1];
            if( removed[(size_t)j1] || ( k1 < FIs && pm.LsMdc && pm.LsMdc[k1*3] > 0 ) ) continue;
            if( !identical( j1, j2 ) )
            {
                if( suspicious( j1, j2 ) )
                    reportSuspicious += fmt::format( "{}{}/{}({})", reportSuspicious.empty() ? "" : ",",
                                                     phName( k1 ), phName( k2 ), dcName( j1 ) );
                continue;
            }
            long int keepK = k1, dropK = k2; const char* why = "first";
            const bool pure1 = k1 >= FIs, pure2 = k2 >= FIs;
            const bool name1 = abbreviates( dcName( j1 ), phName( k1 ) ), name2 = abbreviates( dcName( j2 ), phName( k2 ) );
            if( pure1 != pure2 )      { why = "pure"; if( pure2 ) { keepK = k2; dropK = k1; } }
            else if( name1 != name2 ) { why = "name"; if( name2 ) { keepK = k2; dropK = k1; } }
            hold( jb[(size_t)keepK], jb[(size_t)dropK], "purephase", keepK, dropK, why );
            break;
        }
    }

    if( !reportSuspicious.empty() )
        native_trace_decide( "redundant-dc-suspicious list=%s", reportSuspicious.c_str() );
    if( report.empty() && reportKept.empty() && reportSuspicious.empty() )
        return held;
    if( !held.empty() && pm.pNP && pm.X && pm.Y )
    {   // warm start: the moved amounts must be reflected in the phase totals already derived
        TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
        CalculateConcentrations( pm.X, pm.XF, pm.XFA );
    }
    if( !report.empty() )
        native_trace_decide( "redundant-dc removed=%ld list=%s", (long)held.size(), report.c_str() );
    if( !reportKept.empty() )
        native_trace_decide( "redundant-dc-constrained list=%s", reportKept.c_str() );

    static std::mutex warnedMutex;
    static std::set<std::string> warned;
    const std::string key = report + "|" + reportKept + "|" + reportSuspicious;
    {
        std::lock_guard<std::mutex> lock( warnedMutex );
        if( !warned.insert( key ).second ) return held;
    }
    if( !report.empty() )
        gems_logger->warn(
            "Redundant species: {} duplicate(s) were removed from the solve and are reported as 0 (the "
            "copy kept carries the amount). Removed>kept: {}. Try: delete the duplicates from the project.",
            held.size(), report );
    if( !reportKept.empty() )
        gems_logger->warn(
            "Redundant species kept because a copy has metastability limits (DLL/DUL): {}. Their amounts "
            "are not fixed separately unless the limits differ. Try: remove one copy.", reportKept );
    if( !reportSuspicious.empty() )
        gems_logger->warn(
            "Suspicious species pairs (nothing removed): same stoichiometry and G0 but different H0, S0, "
            "Cp0 or V0. Try: check the data of these entries: {}", reportSuspicious );
    return held;
}

void TMultiBase::RestoreRedundantDCs( const std::vector<RedundantDCHold>& held )
{
    for( const auto& h : held )
    {
        pm.RLC[h.j] = h.rlc;
        pm.DLL[h.j] = h.dll;
        pm.DUL[h.j] = h.dul;
    }
}

/// Warns once per loaded system about two solid solutions that are copies of one another (same end-member formulas and
/// standard energies, whatever their mixing parameters). Changes nothing.
void TMultiBase::CopyDefinitionWarning( const double* g0 )
{
    const double* G = g0 ? g0 : pm.G0;
    if( ( copyDefChecked && !g0 ) || !pm.A || !G ) return;
    copyDefChecked = true;
    const long int N = pm.N, FIs = pm.FIs;
    std::vector<long int> st( (size_t)FIs + 1, 0 );
    for( long int k = 0; k < FIs; k++ ) st[(size_t)k+1] = st[(size_t)k] + pm.L1[k];
    auto key = [&]( long int k ) {
        std::vector<std::vector<double>> v;
        for( long int j = st[(size_t)k]; j < st[(size_t)k+1]; j++ )
        {   std::vector<double> f( pm.A + j*N, pm.A + (j+1)*N ); f.push_back( G[j] ); v.push_back( f ); }
        std::sort( v.begin(), v.end() ); return v; };
    auto solid = [&]( long int k ) { return pm.PHC[k] == PH_SINCOND || pm.PHC[k] == PH_SINDIS; };
    // Each solid solution's key is built once; the checks below compare them.
    std::vector<std::vector<std::vector<double>>> keys( (size_t)FIs );
    for( long int k = 0; k < FIs; k++ ) if( pm.L1[k] > 1 && solid( k ) ) keys[(size_t)k] = key( k );
    std::string pairs; long int n = 0;
    for( long int a = 0; a < FIs; a++ )
    {
        if( pm.L1[a] < 2 || !solid( a ) ) continue;
        const auto& ka = keys[(size_t)a];
        for( long int b = a + 1; b < FIs; b++ )
        {
            if( pm.L1[b] != pm.L1[a] || !solid( b ) || keys[(size_t)b] != ka ) continue;
            auto nm = [&]( long int k ) { std::string t = char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME );
                                          while( !t.empty() && ( t.back() == ' ' || t.back() == '\0' ) ) t.pop_back(); return t; };
            const std::string na = nm( a ), nb = nm( b );
            native_trace_decide( "copydef a=%s b=%s", trace_safe_name( na ).c_str(), trace_safe_name( nb ).c_str() );
            if( n++ < 6 ) pairs += ( pairs.empty() ? "" : ", " ) + na + " / " + nb;
        }
    }
    if( n > 0 )
        ipm_logger->log( first_note_for_system( char_array_to_string( pm.stkey, EQ_RKLEN ).c_str(), "copydef" ) ? spdlog::level::warn : spdlog::level::debug,
                         "The system has {} pair(s) of solid solutions that are copies of one another (same end-members and standard "
                         "energies): {}. Keep both copies only to model a miscibility gap. Try: otherwise switch one copy of each pair off; "
                         "two copies make the result depend on the starting point and cost extra iterations.", n, pairs );
    // A solid solution whose end-members are all in a larger solid solution (same formulas and standard energies):
    // with the same mixing parameters on those end-members, the smaller phase is an edge of the larger one.
    std::string subs; long int m = 0;
    for( long int a = 0; a < FIs; a++ )
    {
        if( pm.L1[a] < 2 || !solid( a ) ) continue;
        const auto& ka = keys[(size_t)a];
        for( long int b = 0; b < FIs; b++ )
        {
            if( b == a || pm.L1[b] <= pm.L1[a] || !solid( b ) ) continue;
            const auto& kb = keys[(size_t)b];
            if( !std::includes( kb.begin(), kb.end(), ka.begin(), ka.end() ) ) continue;
            auto nm = [&]( long int k ) { std::string t = char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME );
                                          while( !t.empty() && ( t.back() == ' ' || t.back() == '\0' ) ) t.pop_back(); return t; };
            const std::string na = nm( a ), nb = nm( b );
            native_trace_decide( "subsetdef small=%s large=%s", trace_safe_name( na ).c_str(), trace_safe_name( nb ).c_str() );
            if( m++ < 6 ) subs += ( subs.empty() ? "" : ", " ) + na + " in " + nb;
            break;
        }
    }
    if( m > 0 )
        ipm_logger->log( first_note_for_system( char_array_to_string( pm.stkey, EQ_RKLEN ).c_str(), "subsetdef" ) ? spdlog::level::warn : spdlog::level::debug,
                         "The system has {} solid solution(s) whose end-members are all in a larger solid solution (same formulas and "
                         "standard energies): {}. Try: if the larger phase has the same mixing parameters for these end-members, "
                         "switch the smaller phase off. Both phases make the result depend on the starting point and cost extra iterations.",
                         m, subs );
    // The same compound in two solid phases: a species whose formula is a positive multiple of a species in another solid phase,
    // with the standard energy scaled by the same factor (a pure phase that is also an end-member, or an end-member per 1/3 formula
    // unit). This is normal modelling, so it is only traced. Moving amount between such species costs almost no energy, so a phase
    // that holds one can leave the equilibrium very slowly.
    std::vector<long int> phOf( (size_t)pm.L, -1 ), stAll( (size_t)pm.FI + 1, 0 );
    for( long int k = 0; k < pm.FI; k++ ) stAll[(size_t)k+1] = stAll[(size_t)k] + pm.L1[k];
    for( long int k = 0; k < pm.FI; k++ ) for( long int j = stAll[(size_t)k]; j < stAll[(size_t)k+1]; j++ ) phOf[(size_t)j] = k;
    auto solidAny = [&]( long int k ) { return pm.PHC[k] == PH_SINCOND || pm.PHC[k] == PH_SINDIS; };
    auto multiple = [&]( long int j, long int q, double& r ) -> bool {   // A_q = r A_j, r > 0, and G_q = r G_j
        r = 0.;
        for( long int i = 0; i < N; i++ )
        {
            const double aj = pm.A[j*N+i], aq = pm.A[q*N+i];
            if( ( aj == 0. ) != ( aq == 0. ) ) return false;
            if( aj == 0. ) continue;
            const double ri = aq / aj;
            if( ri <= 0. ) return false;
            if( r == 0. ) r = ri; else if( std::fabs( ri - r ) > 1e-9 * r ) return false;
        }
        return r > 0. && std::fabs( G[q] - r * G[j] ) <= 1e-8 * std::max( std::fabs( G[q] ), 1. );
    };
    auto dcName = [&]( long int j ) { std::string t = char_array_to_string( pm.SM[j], MAXDCNAME );
                                      while( !t.empty() && ( t.back() == ' ' || t.back() == '\0' ) ) t.pop_back(); return t; };
    auto phName = [&]( long int k ) { std::string t = char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME );
                                      while( !t.empty() && ( t.back() == ' ' || t.back() == '\0' ) ) t.pop_back(); return t; };
    long int nExact = 0, nScaled = 0;
    std::string firstPairs;
    for( long int j = 0; j < pm.L; j++ )
    {
        const long int a = phOf[(size_t)j];
        if( a < 0 || !solidAny( a ) ) continue;
        for( long int q = j + 1; q < pm.L; q++ )
        {
            const long int b = phOf[(size_t)q];
            if( b < 0 || b == a || !solidAny( b ) ) continue;
            double r;
            if( !multiple( j, q, r ) ) continue;
            if( a < FIs && b < FIs && pm.L1[a] == pm.L1[b] && pm.L1[a] > 1 && keys[(size_t)a] == keys[(size_t)b] ) continue;   // a copy phase, reported above
            ( std::fabs( r - 1. ) <= 1e-9 ? nExact : nScaled )++;
            if( nExact + nScaled <= 3 )
                firstPairs += ( firstPairs.empty() ? "" : ", " ) + dcName( q ) + " (" + phName( b ) + ") = " + fmt::format( "{:g}", r ) + " x "
                              + dcName( j ) + " (" + phName( a ) + ")";
            if( nExact + nScaled > 20 ) continue;
            native_trace_decide( "sharedem a=%s:%s b=%s:%s ratio=%.6g", trace_safe_name( phName( a ) ).c_str(), trace_safe_name( dcName( j ) ).c_str(),
                                 trace_safe_name( phName( b ) ).c_str(), trace_safe_name( dcName( q ) ).c_str(), r );
            ipm_logger->debug( "Same compound in two solid phases: {} ({}) = {} x {} ({})", dcName( q ), phName( b ), r, dcName( j ), phName( a ) );
        }
    }
    if( nExact + nScaled > 0 )
    {
        native_trace_decide( "sharedem-sum exact=%ld scaled=%ld", nExact, nScaled );
        ipm_logger->log( first_note_for_system( char_array_to_string( pm.stkey, EQ_RKLEN ).c_str(), "sharedem" ) ? spdlog::level::info : spdlog::level::debug,
                         "The system has {} pair(s) of species that are the same compound in two solid phases ({} with the same formula, "
                         "{} at another formula scale), for example: {}. This is normal modelling. A phase that holds such a species "
                         "can leave the equilibrium slowly and cost extra iterations.", nExact + nScaled, nExact, nScaled, firstPairs );
    }
}
