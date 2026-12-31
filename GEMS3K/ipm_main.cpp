//-------------------------------------------------------------------
// $Id$
//
/// \file ipm_main.cpp
/// Implementation of parts of the Interior Points Method (IPM) module
/// for convex programming Gibbs energy minimization
/// Uses: JAMA/C++ Linear Algebra Package based on the Template
/// Numerical Toolkit (TNT) - an interface for scientific computing in C++,
/// (c) Roldan Pozo, NIST (USA), http://math.nist.gov/tnt/download.html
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

#include "gems3k_timing.h"
#include <cstdlib>
#include <Eigen/Eigenvalues>
#include <Eigen/QR>
#include <Eigen/Cholesky>
#include <cstdarg>
#include <cstring>
#if defined(__linux__)
#include <linux/perf_event.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif
#include "ms_multi.h"
#include "jama_lu.h"
#include "jama_cholesky.h"
#include "kinetics.h"
#include "v_service.h"
#include <spdlog/sinks/stdout_color_sinks.h>
#include <chrono>
#include <mutex>
#include <set>
#include <map>
#include <string>
#include <limits>
#include <cmath>

extern thread_local unsigned long g_balanceQrEpoch;   // defined below
extern thread_local bool g_cgConverged;   // ipm_level.cpp: the last column generation priced every phase

// Thread-safe logger to stdout with colors
std::shared_ptr<spdlog::logger> TMultiBase::ipm_logger = gems3k_logger("ipm");

#define uDDtrace false

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Solver event trace - see the declaration in ms_multi.h. The file is opened in a
/// function-local static (thread-safe initialisation); concurrent fprintf() calls are
/// individually locked, so lines from different threads may interleave but are not corrupted.
FILE* native_trace_file()
{
    static FILE* fp = []() -> FILE*
    {
        const char* fn = std::getenv( "GEMS3K_NATIVE_TRACE_FILE" );
        return fn ? fopen( fn, "a" ) : nullptr;
    }();
    return fp;
}

/// Nesting depth of native_trace_quiet(). While > 0, native_trace_run_header() and
/// native_trace_run_result() write nothing (DECIDE and event records are unaffected). Used for
/// inner solves that belong to one GEM_run() call (e.g. pa_ColdRetryNudges), since the RUN/KEY
/// records are attributed to modes by position.
extern thread_local bool g_aqueousAbsent; // set by the concentration pass when the aqueous phase has no water
static thread_local int native_trace_quiet_depth = 0;
void native_trace_quiet( bool on )
{
    native_trace_quiet_depth += on ? 1 : -1;
}

/// Per-iteration IPM descent record (GEMS3K_IPM_PROBE); see the call site in
/// InteriorPointsMethod().
FILE* ipm_probe_file()
{
    static FILE* fp = []() -> FILE*
    {
        const char* fn = std::getenv( "GEMS3K_IPM_PROBE" );
        return fn ? fopen( fn, "a" ) : nullptr;
    }();
    return fp;
}

/// Warm floor-seed record (GEMS3K_FLOORSEED_PROBE): SEED lines at the warm start, END line after the solve.
FILE* floorseed_probe_file()
{
    static FILE* fp = []() -> FILE*
    {
        const char* fn = std::getenv( "GEMS3K_FLOORSEED_PROBE" );
        return fn ? fopen( fn, "a" ) : nullptr;
    }();
    return fp;
}
thread_local std::vector<long int> g_floorSeedProbe;

/// One DECIDE record - see the declaration in ms_multi.h.
/// pa_IpmAugmentedKKT: fallbacks to the normal equations in the current InteriorPointsMethod()
/// call (reset at its entry); only the first emits DECIDE "ipmkkt-fallback". thread_local
/// because nodes may be solved concurrently on separate threads.
static thread_local long int s_ipmKktFallbacks = 0;
/// pa_IpmQrSortPivot: solves in the current InteriorPointsMethod() call; the first emits DECIDE "ipmqr-sortpivot".
static thread_local long int s_ipmQrSortPivot = 0;
/// pa_IpmQrGivens: steps solved by Givens rotations, and steps that fell back to the pivoted QR, in the current
/// InteriorPointsMethod() call; the first of each emits DECIDE "ipmqr-givens" / "ipmqr-givens-fallback".
static thread_local long int s_ipmQrGivens = 0, s_ipmQrGivensFallback = 0;
/// pa_IpmFullStep: full steps taken in the current InteriorPointsMethod() call; the first emits DECIDE "ipmfullstep".
static thread_local long int s_ipmTailJumps = 0;   // pa_IpmJumpAhead 2: jumps kept in this call
static thread_local long int s_ipmFullSteps = 0;
/// pa_IpmTraceSolidWeight: weights raised in the current InteriorPointsMethod() call; the first emits DECIDE "tracesolidweight".
static thread_local long int s_ipmTraceSolidW = 0;
/// pa_IpmTraceSolidStop: set when the stop test found a present pure solid still above its SI tolerance; the weight of
/// pa_IpmTraceSolidWeight then acts also in a cold call. The extra iterations of this call are counted.
static thread_local bool s_ipmTswLate = false;
static thread_local long int s_ipmTswLateIts = 0;
static bool pure_solid_has_present_twin( const MULTI& pm, long int jb );   // defined before WeightMultipliers()
/// pa_IpmFullStep: criterion at the start of the current run of full steps, the full steps in that run,
/// and the stop flag for the current InteriorPointsMethod() call.
static thread_local double s_ipmFullRunPCI = -1.;
static thread_local long int s_ipmFullRunN = 0;
static thread_local bool s_ipmFullOff = false;
/// pa_IpmKktCond: main-loop steps solved by the normal equations in the current InteriorPointsMethod() call.
static thread_local long int s_ipmKktNormal = 0;
/// pa_IpmBalanceStep: the R factor of the QR that gives pm.U, kept by SolveIpmAugmented() for the
/// mass-balance part of the step (two triangular solves, no new factorisation).
static thread_local std::vector<double> s_feasR;      // N x N upper factor, row-major: R(i,c) = s_feasR[i*N + c]
static thread_local std::vector<long int> s_feasPerm; // column permutation (S P = Q R); identity when not pivoted
static thread_local long int s_feasN = 0;
static thread_local bool s_feasOk = false;
static thread_local bool s_feasKeep = false;          // pa_IpmBalanceStep of the current IPM call
/// pa_IpmBalanceStep: passes tried, passes kept and passes shortened to keep amounts positive, in the current IPM call.
static thread_local long int s_balTried = 0, s_balKept = 0, s_balShort = 0;
/// pa_IpmBalanceStep = 2: corrections in which an IC held only by trace species got those species back.
static thread_local long int s_balTraceIC = 0;
/// pa_IpmBalanceStep = 2: corrections that left out a shrinking pure or vanishing phase, in the current IPM call.
static thread_local long int s_balElemCut = 0;
/// pa_IpmBalanceStep = 2: refinement steps taken with the balance correction, in the current IPM call.
static thread_local long int s_mbrQrSteps = 0;

/// The nonzero entries of the matrix A, by species and by IC, for the balance step. A sum over species that skips
/// the zero entries gives the same result as the full sum, because each IC adds its terms in the same order.
struct BalanceSparseA
{
    const double* A = nullptr;
    long int N = -1, L = -1;
    std::vector<long int> colStart, colIc;    // species j: ICs colIc[colStart[j] .. colStart[j+1]-1]
    std::vector<double> colA;                 // and their entries of A
    std::vector<long int> rowStart, rowDc;    // IC i: species rowDc[rowStart[i] .. rowStart[i+1]-1]
    std::vector<double> copyA;                // the matrix the lists were made from
};
static thread_local BalanceSparseA s_balA;

/// Make s_balA for the matrix of pm. Each IPM call checks the matrix again, so a changed matrix is never used.
static void balance_sparse_build( const MULTI& pm )
{
    BalanceSparseA& s = s_balA;
    s.A = pm.A; s.N = pm.N; s.L = pm.L;
    s.colStart.assign( (size_t)pm.L + 1, 0 ); s.colIc.clear(); s.colA.clear();
    std::vector<long int> rowCount( (size_t)pm.N, 0 );
    for( long int j = 0; j < pm.L; j++ )
    {
        for( long int i = 0; i < pm.N; i++ )
        {   const double a = pm.A[i + j*pm.N];
            if( a != 0. ) { s.colIc.push_back( i ); s.colA.push_back( a ); rowCount[(size_t)i]++; } }
        s.colStart[(size_t)j + 1] = (long int)s.colIc.size();
    }
    s.rowStart.assign( (size_t)pm.N + 1, 0 );
    for( long int i = 0; i < pm.N; i++ ) s.rowStart[(size_t)i + 1] = s.rowStart[(size_t)i] + rowCount[(size_t)i];
    s.rowDc.assign( (size_t)s.rowStart[(size_t)pm.N], 0 );
    std::vector<long int> pos( s.rowStart.begin(), s.rowStart.end() - 1 );
    for( long int j = 0; j < pm.L; j++ )
        for( long int k = s.colStart[(size_t)j]; k < s.colStart[(size_t)j + 1]; k++ )
            s.rowDc[(size_t)pos[(size_t)s.colIc[(size_t)k]]++] = j;
    s.copyA.assign( pm.A, pm.A + (size_t)pm.N * (size_t)pm.L );
}

/// The products a(j,i)*a(j,k) of the normal matrix A^T W A, for every species j and IC pair i <= k below N.
/// They depend only on A and N, so they are made again only when A or N changes.
struct NormalPairs
{
    const double* A = nullptr;
    long int N = -1, L = -1, Na = -1;
    std::vector<double> copyA;
    std::vector<long int> start;   ///< entries of species j: start[j] .. start[j+1]-1
    std::vector<long int> at;      ///< index of the entry (i,k) in the matrix
    std::vector<long int> mirror;  ///< index of (k,i), or -1 on the diagonal
    std::vector<double> prod;      ///< a(j,i) * a(j,k)
};
thread_local NormalPairs s_normalPairs;

static const NormalPairs& normal_pairs( const MULTI& pm, long int N, const long int* arrL, const long int* arrAN )
{
    NormalPairs& s = s_normalPairs;
    const size_t n = (size_t)pm.N * (size_t)pm.L;
    if( s.A == pm.A && s.N == N && s.L == pm.L && s.Na == pm.N && s.copyA.size() == n
        && ( n == 0 || std::memcmp( s.copyA.data(), pm.A, n * sizeof( double ) ) == 0 ) )
        return s;
    s.A = pm.A; s.N = N; s.L = pm.L; s.Na = pm.N;
    s.copyA.assign( pm.A, pm.A + n );
    s.start.assign( (size_t)pm.L + 1, 0 );
    s.at.clear(); s.mirror.clear(); s.prod.clear();
    for( long int jj = 0; jj < pm.L; jj++ )
    {
        s.start[(size_t)jj] = (long int)s.prod.size();
        for( long int k = arrL[jj]; k < arrL[jj+1]; k++ )
        {
            const long int kk = arrAN[k];
            if( kk >= N )
                continue;
            const double akk = pm.A[kk + jj*pm.N];
            for( long int i = k; i < arrL[jj+1]; i++ )
            {
                const long int ii = arrAN[i];
                if( ii >= N )
                    continue;
                s.prod.push_back( pm.A[ii + jj*pm.N] * akk );
                s.at.push_back( ii + kk*N );
                s.mirror.push_back( ii != kk ? kk + ii*N : -1 );
            }
        }
    }
    s.start[(size_t)pm.L] = (long int)s.prod.size();
    return s;
}

/// Make s_balA again only if the matrix differs from the one it was made from.
static void balance_sparse_refresh( const MULTI& pm )
{
    const BalanceSparseA& s = s_balA;
    const size_t n = (size_t)pm.N * (size_t)pm.L;
    if( s.A == pm.A && s.N == pm.N && s.L == pm.L && s.copyA.size() == n
        && ( n == 0 || std::memcmp( s.copyA.data(), pm.A, n * sizeof( double ) ) == 0 ) )
        return;
    balance_sparse_build( pm );
}

/// s_balA for pm, made again if it belongs to another matrix.
static const BalanceSparseA& balance_sparse( const MULTI& pm )
{
    if( s_balA.A != pm.A || s_balA.N != pm.N || s_balA.L != pm.L ) balance_sparse_build( pm );
    return s_balA;
}

/// r = B - A amt for all N ICs, and the worst residual relative to its bar B[i] * DHBM over the first N - E ICs,
/// as in native_trace_mb_of(). The terms of each IC are added in species order, so r is the same as the full sum.
static double balance_residual( const MULTI& pm, const BalanceSparseA& sa, const double* amt, std::vector<double>& r )
{
    r.assign( pm.B, pm.B + pm.N );
    for( long int j = 0; j < pm.L; j++ )
    {   const double x = amt[j];
        if( x == 0. ) continue;
        for( long int k = sa.colStart[(size_t)j]; k < sa.colStart[(size_t)j + 1]; k++ )
            r[(size_t)sa.colIc[(size_t)k]] -= sa.colA[(size_t)k] * x; }
    double relOut = 0.;
    for( long int i = 0; i < pm.N - pm.E; i++ )
    {   const double a = fabs( r[(size_t)i] );
        const double bar = pm.B[i] * pm.DHBM;
        const double rel = bar > 0. ? a / bar : ( a > 0. ? 1e300 : 0. );
        if( rel > relOut ) relOut = rel; }
    return relOut;
}

/// The largest part (at most 1) of the balance correction d that keeps every amount inside its limits.
/// It stops 1 % short of a limit, and returns 0 if d moves an amount already on a kinetic limit further out.
static double balance_correction_step( const MULTI& pm, const double* amt, const std::vector<double>& d )
{
    double sf = 1.;
    for( long int j = 0; j < pm.L; j++ )
    {
        const double dj = d[(size_t)j];
        const char rl = pm.RLC ? pm.RLC[j] : NO_LIM;
        if( dj < 0. )
        {
            const bool hasLo = pm.DLL && ( rl == NO_LIM || rl == LOWER_LIM || rl == BOTH_LIM );
            const double lo = hasLo ? std::max( pm.DLL[j], 0. ) : 0.;
            if( amt[j] > lo ) sf = std::min( sf, 0.99 * ( amt[j] - lo ) / -dj );
            else if( lo > 0. ) sf = 0.;
        }
        else if( dj > 0. && pm.DUL && ( rl == UPPER_LIM || rl == BOTH_LIM ) )
        {
            if( amt[j] < pm.DUL[j] ) sf = std::min( sf, 0.99 * ( pm.DUL[j] - amt[j] ) / dj );
            else sf = 0.;
        }
    }
    return sf;
}

/// pa_IpmBalanceStep = 2: the mass-balance correction d with A d = r and the smallest weighted size (weights pm.W),
/// for the amounts amt (pm.X in the IPM step, pm.Y in the mass-balance refinement). The IC dropRow (if >= 0) is left
/// out: on a redox-free system the H balance depends on the O and charge balances (Shvarov 1987).
/// It uses its own QR of sqrt(W) A^T with each IC column scaled to length 1, and d = sqrt(W) Q R^-T P^T (r / c).
/// A species that the correction would take below 1 % of its amount keeps its amount; the correction is then
/// solved again without it (at most four times). Returns false when no correction can be made.
/// traceBack gives an IC that only trace species hold those species back. The repair after the refinement turns it off,
/// so that it does not accept a start that only moved the trace balances.
static bool balance_correction_qr( const MULTI& pm, const double* amt, long int N, const std::vector<double>& r, std::vector<double>& d,
                                   long int dropRow = -1, bool traceBack = true )
{
    g_solverWork.bal++;
    std::vector<char> blocked( (size_t)pm.L, 0 );
    for( int attempt = 0; attempt < 4; attempt++ )
    {
        std::fill( d.begin(), d.end(), 0. );
        // A species below 1e-10 of the amount of its phase gets no correction: it carries no mass that matters, and
        // keeping it alive would limit the length of every later IPM step.
        const double balTrace = 1e-10;
        std::vector<double> phTot;
        if( balTrace > 0. )
        {   phTot.assign( (size_t)pm.L, 0. );
            long int jb = 0;
            for( long int k = 0; k < pm.FI; k++ )
            {   double t = 0.;
                for( long int q = jb; q < jb + pm.L1[k]; q++ ) t += amt[q];
                for( long int q = jb; q < jb + pm.L1[k]; q++ ) phTot[(size_t)q] = t;
                jb += pm.L1[k]; } }
        std::vector<long int> js;
        std::vector<char> inJs( (size_t)pm.L, 0 );
        bool traceIC = false;
        auto usable = [&]( long int j ) {
            return amt[j] > std::min( pm.lowPosNum, pm.DcMinM ) && pm.W[j] > 0. && !blocked[(size_t)j]; };
        // A pure phase, or a phase whose every species carries below 1e-10 of each element it holds, also gets no
        // correction while the IPM step makes it smaller. Its species are never small against their own phase, so
        // the rule above misses them. A phase that the step makes larger keeps its correction, so it can grow.
        static const int s_balElem = getenv( "GEMS3K_EXP_BALELEM" ) ? atoi( getenv( "GEMS3K_EXP_BALELEM" ) ) : 3;
        const BalanceSparseA& sa = balance_sparse( pm );
        // Only the nonzero entries of A are read; they are in IC order.
        auto elemTrace = [&]( long int j ) {
            bool any = false;
            for( long int k = sa.colStart[(size_t)j]; k < sa.colStart[(size_t)j + 1]; k++ )
            {   const long int i = sa.colIc[(size_t)k];
                if( i >= N ) break;
                if( !( pm.B[i] > 0. ) ) continue;
                any = true;
                if( fabs( sa.colA[(size_t)k] ) * amt[j] >= balTrace * pm.B[i] ) return false; }
            return any; };
        std::vector<char> phTrace( (size_t)pm.L, 0 );
        if( s_balElem > 0 )
        {   long int jb = 0;
            for( long int k = 0; k < pm.FI; k++ )
            {   bool all = true;
                // mode 3: only in the IPM step (amt is pm.X, pm.Y the previous point) and only while the phase shrinks
                if( s_balElem >= 3 )
                    for( long int q = jb; q < jb + pm.L1[k] && all; q++ ) all = ( amt == pm.X ) && pm.X[q] <= pm.Y[q];
                for( long int q = jb; q < jb + pm.L1[k] && all; q++ ) all = elemTrace( q );
                // mode 1: every element-trace species (test only); mode 2: whole phase element-trace
                for( long int q = jb; q < jb + pm.L1[k]; q++ )
                    phTrace[(size_t)q] = s_balElem == 1 ? elemTrace( q ) : all;
                jb += pm.L1[k]; } }
        bool elemCut = false;
        for( long int j = 0; j < pm.L; j++ )
            if( usable( j ) && !( balTrace > 0. && amt[j] < balTrace * phTot[(size_t)j] ) )
            {   if( phTrace[(size_t)j] ) { elemCut = true; continue; }
                js.push_back( j ); inJs[(size_t)j] = 1; }
        if( elemCut && attempt == 0 ) s_balElemCut++;
        // An IC that is held only by trace species (for example Na at 1e-9 mol) gets those species back.
        // Without them, the balance of that IC cannot be corrected and the IPM loop does not stop.
        for( long int i = 0; i < N; i++ )
        {
            if( i == dropRow || !( pm.B[i] > 0. ) ) continue;
            const long int k0 = sa.rowStart[(size_t)i], k1 = sa.rowStart[(size_t)i + 1];
            bool held = false;
            for( long int k = k0; k < k1 && !held; k++ ) held = inJs[(size_t)sa.rowDc[(size_t)k]];
            if( held || !traceBack ) continue;
            bool added = false;
            for( long int k = k0; k < k1; k++ )
            {   const long int j = sa.rowDc[(size_t)k];
                if( !inJs[(size_t)j] && usable( j ) ) { inJs[(size_t)j] = 1; added = true; } }
            if( added ) traceIC = true;
        }
        if( traceIC ) s_balTraceIC++;
        js.clear();
        for( long int j = 0; j < pm.L; j++ ) if( inJs[(size_t)j] ) js.push_back( j );
        const long int La = (long int)js.size();
        std::vector<long int> ics;
        for( long int i = 0; i < N; i++ ) if( i != dropRow ) ics.push_back( i );
        const long int Nc = (long int)ics.size();
        if( La < Nc )
            return attempt > 0;
        // The factor depends only on the species set, their weights, the balance rows used and the matrix A. The passes of one IPM step
        // share the weights, so a factor made for the same set and weights is used again.
        // A factor is not kept across solves: A can change at the same address (the volume column at a new T and P).
        static thread_local struct { const double* A = nullptr; unsigned long epoch = 0; long int N = -1, rows = -1, drop = -2; std::vector<long int> js;
                                     std::vector<double> w; Eigen::VectorXd c; Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr;
                                     bool ne = false; Eigen::MatrixXd S; Eigen::LDLT<Eigen::MatrixXd> ldlt; } fc;
        // A system of full rank is solved from the small matrix S^T S (one row and column per IC), which costs far
        // less than the QR of S; a nearly dependent one keeps the QR. GEMS3K_EXP_BALNE=0 always uses the QR (test only).
        static const bool s_balNE = !getenv( "GEMS3K_EXP_BALNE" ) || atoi( getenv( "GEMS3K_EXP_BALNE" ) ) != 0;
        bool same = fc.A == pm.A && fc.epoch == g_balanceQrEpoch && fc.N == pm.N && fc.rows == N && fc.drop == dropRow && fc.js == js;
        for( long int q = 0; same && q < La; q++ ) same = fc.w[(size_t)q] == pm.W[js[(size_t)q]];
        // Column of each balance row in the small system (-1: row left out).
        // The sparse columns list all ICs, also those beyond N.
        std::vector<long int> pos( (size_t)pm.N, -1 );
        for( long int i = 0; i < Nc; i++ ) pos[(size_t)ics[(size_t)i]] = i;
        if( !same )
        {
            // Column scales c_i = |sqrt(W) A_i| over the species in js, from the few ICs each species holds.
            fc.c = Eigen::VectorXd::Zero( Nc );
            for( long int q = 0; q < La; q++ )
            {   const long int jq = js[(size_t)q]; const double w = pm.W[jq];
                for( long int k = sa.colStart[(size_t)jq]; k < sa.colStart[(size_t)jq + 1]; k++ )
                {   const long int ci = pos[(size_t)sa.colIc[(size_t)k]];
                    if( ci >= 0 ) fc.c( ci ) += w * sa.colA[(size_t)k] * sa.colA[(size_t)k]; } }
            for( long int i = 0; i < Nc; i++ )
            {   fc.c( i ) = sqrt( fc.c( i ) );
                if( !( fc.c( i ) > 0. ) ) fc.c( i ) = 1.; }
            fc.ne = false;
            if( s_balNE )
            {
                // S^T S with S = sqrt(W) A^T / c, summed species by species over their own ICs only.
                Eigen::MatrixXd G = Eigen::MatrixXd::Zero( Nc, Nc );
                for( long int q = 0; q < La; q++ )
                {   const long int jq = js[(size_t)q]; const double w = pm.W[jq];
                    const long int k0 = sa.colStart[(size_t)jq], k1 = sa.colStart[(size_t)jq + 1];
                    for( long int k = k0; k < k1; k++ )
                    {   const long int ci = pos[(size_t)sa.colIc[(size_t)k]];
                        if( ci < 0 ) continue;
                        const double wa = w * sa.colA[(size_t)k] / fc.c( ci );
                        for( long int m = k0; m < k1; m++ )
                        {   const long int cm = pos[(size_t)sa.colIc[(size_t)m]];
                            if( cm >= 0 ) G( ci, cm ) += wa * sa.colA[(size_t)m] / fc.c( cm ); } } }
                fc.ldlt.compute( G );
                const Eigen::VectorXd D = fc.ldlt.vectorD();
                const double dMax = D.cwiseAbs().maxCoeff();
                // columns of unit length: a pivot below 1e-10 of the largest means a dependent IC, which the QR handles
                fc.ne = fc.ldlt.info() == Eigen::Success && dMax > 0. && D.minCoeff() > 1e-10 * dMax;
            }
            if( !fc.ne )
            {
                Eigen::MatrixXd S( La, Nc );
                for( long int q = 0; q < La; q++ )
                {   const double sw = sqrt( pm.W[js[(size_t)q]] );
                    for( long int i = 0; i < Nc; i++ ) S( q, i ) = sw * pm.A[ics[(size_t)i] + js[(size_t)q]*pm.N] / fc.c( i ); }
                fc.qr.compute( S );
            }
            fc.A = pm.A; fc.epoch = g_balanceQrEpoch; fc.N = pm.N; fc.rows = N; fc.drop = dropRow; fc.js = js;
            fc.w.resize( (size_t)La );
            for( long int q = 0; q < La; q++ ) fc.w[(size_t)q] = pm.W[js[(size_t)q]];
        }
        const Eigen::VectorXd& c = fc.c;
        if( fc.ne )
        {   // d_j = W_j sum_i A_ij y_i / c_i with (S^T S) y = r / c: the same smallest correction as the QR gives
            Eigen::VectorXd rc( Nc );
            for( long int i = 0; i < Nc; i++ ) rc( i ) = r[(size_t)ics[(size_t)i]] / c( i );
            const Eigen::VectorXd y = fc.ldlt.solve( rc );
            bool bad = false;
            for( long int q = 0; q < La; q++ )
            {   const long int jq = js[(size_t)q];
                double sum = 0.;
                for( long int k = sa.colStart[(size_t)jq]; k < sa.colStart[(size_t)jq + 1]; k++ )
                {   const long int ci = pos[(size_t)sa.colIc[(size_t)k]];
                    if( ci >= 0 ) sum += sa.colA[(size_t)k] * y( ci ) / c( ci ); }
                d[(size_t)jq] = pm.W[jq] * sum;
                if( !std::isfinite( d[(size_t)jq] ) ) bad = true; }
            if( bad ) { std::fill( d.begin(), d.end(), 0. ); return false; }
        }
        else
        {
        const Eigen::ColPivHouseholderQR<Eigen::MatrixXd>& qr = fc.qr;
        const long int rank = (long int)qr.rank();
        const Eigen::MatrixXd& QR = qr.matrixQR();
        // R^T t = P^T (r / c) on the independent directions; the dependent ones get no correction.
        Eigen::VectorXd t = Eigen::VectorXd::Zero( La );
        for( long int k = 0; k < rank; k++ )
        {   const long int i = qr.colsPermutation().indices()( k );
            double sum = r[(size_t)ics[(size_t)i]] / c( i );
            for( long int m = 0; m < k; m++ ) sum -= QR( m, k ) * t( m );
            t( k ) = sum / QR( k, k ); }
        const Eigen::VectorXd e = qr.householderQ() * t;
        for( long int q = 0; q < La; q++ )
        {   const long int j = js[(size_t)q];
            d[(size_t)j] = sqrt( pm.W[j] ) * e( q );
            if( !std::isfinite( d[(size_t)j] ) ) { std::fill( d.begin(), d.end(), 0. ); return false; } }
        }
        long int nBlocked = 0;
        for( long int j = 0; j < pm.L; j++ )
            if( d[(size_t)j] < -0.99 * amt[j] ) { blocked[(size_t)j] = 1; nBlocked++; }
        if( nBlocked == 0 )
            break;
    }
    return true;
}

bool first_note_for_system( const char* systemKey, const std::string& noteKey )
{
    thread_local std::set<std::string> seen;
    if( seen.size() > 256 ) seen.clear();
    return seen.insert( std::string( systemKey ? systemKey : "", 0, 20 ) + "|" + noteKey ).second;
}

void native_trace_decide( const char* fmt, ... )
{
    FILE* ntf = native_trace_file();
    if( !ntf )
        return;                       // zero cost when the trace is not enabled
    fputs( "DECIDE ", ntf );
    va_list ap;
    va_start( ap, fmt );
    vfprintf( ntf, fmt, ap );
    va_end( ap );
    fputc( '\n', ntf );
    fflush( ntf );
}

/// Processor instructions of this thread so far, for the COST record; -1 where the system does not allow the counter.
static long long trace_instructions()
{
#if defined(__linux__)
    static thread_local int fd = -2;
    if( fd == -2 )
    {
        struct perf_event_attr at;
        memset( &at, 0, sizeof at );
        at.size = sizeof at;
        at.type = PERF_TYPE_HARDWARE;
        at.config = PERF_COUNT_HW_INSTRUCTIONS;
        at.exclude_kernel = 1;
        at.exclude_hv = 1;
        fd = (int)syscall( SYS_perf_event_open, &at, 0, -1, -1, 0 );
    }
    long long v = -1;
    if( fd >= 0 && read( fd, &v, sizeof v ) == (ssize_t)sizeof v )
        return v;
#endif
    return -1;
}
/// State at the start of the traced call, for the COST record.
static thread_local SolverWork s_costStart;
static thread_local long long s_costInstr = -1;

/// Complete run configuration, once per GEM_run() call, for every solver mode. Three lines:
/// RUN (mode, T, P, system shape), BULK (the bulk composition with IC names) and SET (every
/// BASE_PARAM field in force), plus EFF (below). Written into the GEMS3K_NATIVE_TRACE_FILE trace
/// from TNode::GEM_run(), so it covers AOP/SOP/ROP/HOP/SHP as well as native. pm.B[] is read
/// in caller units (after unpackDataBr(), before any internal rescaling).
void native_trace_run_header( const MULTI& pm, const BASE_PARAM* pa, long int mode )
{
    // One call, one certificate: reset the free-dual search result here, since only the
    // header is guaranteed to run before the dispatch that may set it.
    native_cert_dualfree_reset();
    FILE* ntf = native_trace_file();
    if( !ntf || !pa || native_trace_quiet_depth > 0 )
        return;

    const char* mname;
    switch( mode )
    {
      case 1:  mname = "AIA";  break;
      case 5:  mname = "SIA";  break;
      case 10: mname = "AOP";  break;
      case 14: mname = "SOP";  break;
      case 18: mname = "ROP";  break;
      case 22: mname = "HOP";  break;
      case 26: mname = "SHP";  break;
      default: mname = "?";    break;
    }

    s_costStart = g_solverWork;
    s_costInstr = trace_instructions();
    // The requested T and P: pm.T and pm.P are set later, when the thermodynamic data are loaded.
    fprintf( ntf, "RUN   mode=%s(%ld) pNP=%ld TK=%.4f Pbar=%.6e"
                  " N=%ld L=%ld Ls=%ld FI=%ld FIs=%ld LO=%ld\n",
             mname, (long)mode, (long)pm.pNP, pm.Tc, pm.Pc,
             (long)pm.N, (long)pm.L, (long)pm.Ls,
             (long)pm.FI, (long)pm.FIs, (long)pm.LO );

    fprintf( ntf, "BULK " );
    for( long int i = 0; i < pm.N; i++ )
    {
        // pm.SB[] is a fixed-width packed char array, so the name comes back
        // blank-padded; trim it or the line stops parsing on whitespace.
        std::string icn = char_array_to_string( pm.SB[i], MAXICNAME );
        while( !icn.empty() && icn.back() == ' ' ) icn.pop_back();
        fprintf( ntf, " %s=%.10e", icn.c_str(), pm.B[i] );
    }
    fprintf( ntf, "\n" );

    // One line, key=value, every field of BASE_PARAM in declaration order. Keep this list in
    // step with BASE_PARAM (ms_multi.h): a field missing here is invisible in the trace.
    fprintf( ntf, "SET  "
             " pa_PC=%d pa_PD=%d pa_PRD=%d pa_PSM=%d pa_DP=%d pa_DW=%d pa_DT=%d"
             " pa_PLLG=%d pa_PE=%d pa_IIM=%d"
             " pa_DG=%.6e pa_DHB=%.6e pa_DS=%.6e pa_DK=%.6e pa_DF=%.6e pa_DFM=%.6e"
             " pa_DFYw=%.6e pa_DFYaq=%.6e pa_DFYid=%.6e pa_DFYr=%.6e pa_DFYh=%.6e"
             " pa_DFYc=%.6e pa_DFYs=%.6e pa_DB=%.6e pa_AG=%.6e pa_DGC=%.6e"
             " pa_GAR=%.6e pa_GAH=%.6e pa_GAS=%.6e pa_DNS=%.6e pa_XwMin=%.6e"
             " pa_ScMin=%.6e pa_DcMin=%.6e pa_PhMin=%.6e pa_ICmin=%.6e"
             " pa_EPS=%.6e pa_IEPS=%.6e pa_DKIN=%.6e"
             " pa_PSTALL=%d pa_OptimaTol=%.6e pa_LogBarrierTau=%.6e"
             " pa_OptimaMaxStepRatio=%.6e pa_PhaseHessianFloor=%.6e"
             " pa_OptimaStallWindow=%ld pa_OptimaMaxSeconds=%.6e"
             " pa_OptimaFDHessian=%ld pa_OptimaMoleFracHessian=%ld"
             " pa_OptimaPhaseCompaction=%ld pa_OptimaFDHessianDelay=%ld"
             " pa_OptimaDcFloor=%.6e pa_MbClassRule=%.6e pa_MbTrendPhaseDecay=%ld"
             " pa_OptimaEarlyStabilityAt=%ld pa_OptimaDimReduce=%ld"
             " pa_OptimaDimReduceTol=%.6e pa_MbPivotSplit=%ld pa_OptimaZeroAbsent=%ld"
             " pa_OptimaReadmitSeed=%.6e pa_IpmStallWindow=%d pa_MbReproject=%d"
             " pa_DeterminacyWarn=%.6e pa_ColdRetryNudges=%ld"
             " pa_OptimaPreSolveFirstIters=%ld pa_LpDualFillout=%ld"
             " pa_FilloutBudget=%.6e pa_StabTPD=%ld"
             " pa_IpmAugmentedKKT=%ld pa_IpmLoopTweaks=%ld"
             " pa_OptimaLineSearch=%.6e pa_OptimaFDDiagFloor=%ld"
             " pa_OptimaLSStallEscape=%ld pa_OptimaLSWindow=%ld pa_OptimaLSRejectWorse=%ld"
             " pa_OptimaTpdAccept=%.6e pa_OptimaCgSeed=%.6e pa_OptimaColdRetry=%ld pa_OptimaFinish=%ld pa_OptimaAcceptRepair=%ld pa_NativeOptimaFinish=%ld pa_OptimaCollapseCheck=%ld"
             " pa_OptimaFastFirst=%ld pa_OptimaFloorCurvature=%ld pa_OptimaEmptySolvent=%ld pa_OptimaTpdVeto=%ld pa_OptimaEmptyPreSolveSkip=%ld pa_OptimaTwinReadmit=%ld pa_OptimaDryRetry=%ld pa_OptimaCallCap=%ld pa_OptimaCapNudges=%ld pa_OptimaFinishFirst=%ld pa_OptimaFastFrozen=%ld pa_OptimaFastDiverge=%g pa_OptimaRedoxFree=%ld pa_OptimaFastRises=%ld pa_OptimaPreSolveSeed=%ld pa_OptimaColdLevel=%ld pa_OptimaLevelStart=%ld pa_OptimaFastCollapse=%ld pa_OptimaFrozenCut=%ld pa_OptimaDryOut=%ld pa_OptimaTailStop=%ld pa_OptimaTailStopWarm=%ld pa_OptimaTailDryOnly=%ld pa_OptimaWaterKeep=%ld pa_OptimaSnapLeaving=%ld pa_OptimaPartialPivLU=%ld pa_IpmQrSortPivot=%ld pa_OptimaLSWarmTrials=%ld pa_TpdStrongBasins=%ld pa_IpmLevelStart=%ld pa_OptimaFastAcceptCut=%ld pa_OptimaLevelFinish=%ld pa_IpmNoProgress=%ld pa_OptimaFDPureSkip=%ld pa_OptimaFinishStall=%ld pa_OptimaTraceRespread=%ld pa_FailRescue=%ld pa_RescueWalkSteps=%ld pa_RescueBudget=%ld pa_OptimaStallNetFactor=%ld pa_IpmTwinSplit=%g pa_OptimaTwinLabel=%ld pa_PhaseSmoothing=%ld pa_IpmBalanceStep=%ld pa_PsscCleanupBudget=%ld pa_DcMinMolecule=%ld pa_IpmJumpAhead=%ld pa_OptimaJumpAhead=%ld pa_TracePolish=%g pa_IpmWarmAbsent=%ld pa_IpmFullStep=%g pa_IpmKktCond=%g pa_IpmQrGivens=%ld pa_SatTest=%g pa_OptimaCopySwap=%ld pa_IpmTwinLabel=%ld pa_NoWaterLogO2=%g pa_IpmNoProgressNoSS=%ld pa_OptimaTpdReseed=%ld pa_OptimaExactActivity=%ld pa_OptimaHydDissolve=%ld pa_OptimaWaterCap=%ld pa_OptimaStallWindowWarm=%ld pa_OptimaEarlyCapWait=%ld pa_OptimaColdTieSeed=%.6e pa_OptimaFinishPolish=%ld pa_NativeFinishTarget=%ld pa_OptimaLSSkipHessian=%ld pa_OptimaDryTrapFloor=%.6e pa_IpmBrineDryStart=%.6e pa_HopLegCap=%ld pa_HopAcceptRepair=%ld pa_HopNoProgTargets=%ld pa_HopPHAgree=%.6e pa_OptimaPolishGiveUp=%ld pa_IpmWarmMbrOptima=%ld pa_FixedAmountCheck=%ld pa_NativeRescueCap=%ld pa_OptimaStallNetFloor=%ld pa_OptimaNetDefer=%ld pa_OptimaStallReseed=%ld pa_OptimaTwinProbe=%ld pa_OptimaFinishSkip=%.6e pa_SitWaterActivity=%ld pa_DaviesWaterActivity=%ld pa_SitNeutralSelf=%ld pa_SitMolalScale=%ld pa_SystemWaterMass=%ld pa_OptimaTailTraceTpd=%ld pa_OptimaDryTrapStall=%ld pa_OptimaWaterGuard=%g pa_OptimaLowRankSolve=%ld pa_OptimaWaterGuardEarly=%ld pa_WarmFloorSeed=%ld pa_IpmTraceSolidWeight=%g pa_IpmWaterLost=%ld pa_AqActivityPrimal=%ld pa_PsscLimitBounds=%ld pa_IpmMolalEnergy=%ld pa_OptimaIdealExact=%ld pa_OptimaSolutionSecant=%ld pa_IpmTraceSolidStop=%g pa_OptimaFloorFit=%g pa_OptimaHelperTol=%g pa_OptimaDenseRetry=%ld pa_PhaseSmoothingMin=%g pa_AqSmoothingMin=%g pa_OptimaTailRepair=%ld pa_PhaseSmoothingNear=%g pa_PhaseSmoothingFlips=%ld pa_IpmColdAbsent=%ld pa_OptimaWarmFloorPin=%.10g pa_OptimaLSWarm=%ld pa_OptimaKeepMassCheck=%ld pa_OptimaWarmFloorPinSteady=%.10g pa_OptimaRescaleRepair=%ld pa_OptimaReuse=%ld pa_OptimaSurfaceCap=%ld pa_DaviesMolalScale=%ld pa_HelgesonPublished=%ld pa_LevelCopySplit=%ld\n",
             (int)pa->PC, (int)pa->PD, (int)pa->PRD, (int)pa->PSM, (int)pa->DP,
             (int)pa->DW, (int)pa->DT, (int)pa->PLLG, (int)pa->PE, (int)pa->IIM,
             pa->DG, pa->DHB, pa->DS, pa->DK, pa->DF, pa->DFM,
             pa->DFYw, pa->DFYaq, pa->DFYid, pa->DFYr, pa->DFYh,
             pa->DFYc, pa->DFYs, pa->DB, pa->AG, pa->DGC,
             pa->GAR, pa->GAH, pa->GAS, pa->DNS, pa->XwMin,
             pa->ScMin, pa->DcMin, pa->PhMin, pa->ICmin,
             pa->EPS, pa->IEPS, pa->DKIN,
             (int)pa->PSTALL, pa->OptimaTol, pa->LogBarrierTau,
             pa->OptimaMaxStepRatio, pa->PhaseHessianFloor,
             (long)pa->OptimaStallWindow, pa->OptimaMaxSeconds,
             (long)pa->OptimaFDHessian, (long)pa->OptimaMoleFracHessian,
             (long)pa->OptimaPhaseCompaction, (long)pa->OptimaFDHessianDelay,
             pa->OptimaDcFloor, pa->MbClassRule, (long)pa->MbTrendPhaseDecay,
             (long)pa->OptimaEarlyStabilityAt, (long)pa->OptimaDimReduce,
             pa->OptimaDimReduceTol, (long)pa->MbPivotSplit,
             (long)pa->OptimaZeroAbsent, pa->OptimaReadmitSeed,
             (int)pa->IpmStallWindow, (int)pa->MbReproject, pa->DeterminacyWarn,
             (long)pa->ColdRetryNudges, (long)pa->OptimaPreSolveFirstIters,
             (long)pa->LpDualFillout, pa->FilloutBudget, (long)pa->StabTPD,
             (long)pa->IpmAugmentedKKT, (long)pa->IpmLoopTweaks,
             pa->OptimaLineSearch, (long)pa->OptimaFDDiagFloor,
             (long)pa->OptimaLSStallEscape, (long)pa->OptimaLSWindow,
             (long)pa->OptimaLSRejectWorse,
             pa->OptimaTpdAccept, pa->OptimaCgSeed, (long)pa->OptimaColdRetry, (long)pa->OptimaFinish,
             (long)pa->OptimaAcceptRepair, (long)pa->NativeOptimaFinish, (long)pa->OptimaCollapseCheck,
             (long)pa->OptimaFastFirst, (long)pa->OptimaFloorCurvature, (long)pa->OptimaEmptySolvent, (long)pa->OptimaTpdVeto, (long)pa->OptimaEmptyPreSolveSkip, (long)pa->OptimaTwinReadmit, (long)pa->OptimaDryRetry, (long)pa->OptimaCallCap, (long)pa->OptimaCapNudges, (long)pa->OptimaFinishFirst, (long)pa->OptimaFastFrozen, pa->OptimaFastDiverge, (long)pa->OptimaRedoxFree, (long)pa->OptimaFastRises,
             (long)pa->OptimaPreSolveSeed, (long)pa->OptimaColdLevel, (long)pa->OptimaLevelStart,
             (long)pa->OptimaFastCollapse, (long)pa->OptimaFrozenCut, (long)pa->OptimaDryOut, (long)pa->OptimaTailStop,
             (long)pa->OptimaTailStopWarm, (long)pa->OptimaTailDryOnly, (long)pa->OptimaWaterKeep, (long)pa->OptimaSnapLeaving, (long)pa->OptimaPartialPivLU, (long)pa->IpmQrSortPivot, (long)pa->OptimaLSWarmTrials,
             (long)pa->TpdStrongBasins, (long)pa->IpmLevelStart, (long)pa->OptimaFastAcceptCut, (long)pa->OptimaLevelFinish, (long)pa->IpmNoProgress, (long)pa->OptimaFDPureSkip, (long)pa->OptimaFinishStall, (long)pa->OptimaTraceRespread, (long)pa->FailRescue, (long)pa->RescueWalkSteps, (long)pa->RescueBudget, (long)pa->OptimaStallNetFactor, pa->IpmTwinSplit, (long)pa->OptimaTwinLabel, (long)pa->PhaseSmoothing, (long)pa->IpmBalanceStep, (long)pa->PsscCleanupBudget, (long)pa->DcMinMolecule, (long)pa->IpmJumpAhead, (long)pa->OptimaJumpAhead, pa->TracePolish, (long)pa->IpmWarmAbsent, pa->IpmFullStep, pa->IpmKktCond, (long)pa->IpmQrGivens, (double)pa->SatTest, (long)pa->OptimaCopySwap, (long)pa->IpmTwinLabel, (double)pa->NoWaterLogO2, (long)pa->IpmNoProgressNoSS, (long)pa->OptimaTpdReseed, (long)pa->OptimaExactActivity, (long)pa->OptimaHydDissolve, (long)pa->OptimaWaterCap, (long)pa->OptimaStallWindowWarm, (long)pa->OptimaEarlyCapWait, pa->OptimaColdTieSeed, (long)pa->OptimaFinishPolish, (long)pa->NativeFinishTarget, (long)pa->OptimaLSSkipHessian, pa->OptimaDryTrapFloor, pa->IpmBrineDryStart, (long)pa->HopLegCap, (long)pa->HopAcceptRepair, (long)pa->HopNoProgTargets, pa->HopPHAgree, (long)pa->OptimaPolishGiveUp, (long)pa->IpmWarmMbrOptima, (long)pa->FixedAmountCheck, (long)pa->NativeRescueCap, (long)pa->OptimaStallNetFloor, (long)pa->OptimaNetDefer, (long)pa->OptimaStallReseed, (long)pa->OptimaTwinProbe, pa->OptimaFinishSkip, (long)pa->SitWaterActivity, (long)pa->DaviesWaterActivity, (long)pa->SitNeutralSelf, (long)pa->SitMolalScale, (long)pa->SystemWaterMass, (long)pa->OptimaTailTraceTpd, (long)pa->OptimaDryTrapStall, pa->OptimaWaterGuard, (long)pa->OptimaLowRankSolve, (long)pa->OptimaWaterGuardEarly, (long)pa->WarmFloorSeed, pa->IpmTraceSolidWeight, (long)pa->IpmWaterLost, (long)pa->AqActivityPrimal, (long)pa->PsscLimitBounds, (long)pa->IpmMolalEnergy, (long)pa->OptimaIdealExact, (long)pa->OptimaSolutionSecant, pa->IpmTraceSolidStop, pa->OptimaFloorFit, pa->OptimaHelperTol, (long)pa->OptimaDenseRetry, pa->PhaseSmoothingMin, pa->AqSmoothingMin, (long)pa->OptimaTailRepair, pa->PhaseSmoothingNear, (long)pa->PhaseSmoothingFlips, (long)pa->IpmColdAbsent, pa->OptimaWarmFloorPin, (long)pa->OptimaLSWarm, (long)pa->OptimaKeepMassCheck, pa->OptimaWarmFloorPinSteady, (long)pa->OptimaRescaleRepair, (long)pa->OptimaReuse, (long)pa->OptimaSurfaceCap, (long)pa->DaviesMolalScale, (long)pa->HelgesonPublished, (long)pa->LevelCopySplit );

    // ---- EFF: the effective value of every auto-gated setting -------------
    // The SET line is literal (what the project file carries). For a three-valued field a
    // configured 0 means "decide from the problem", so each such field is resolved here
    // through the same function the solver calls, and printed with its gate inputs: `_cfg` is
    // the configured value, `_eff` what the solver will use. Any new auto-gated field must be
    // added here. The header runs before the solve, so for the pre-solve it reports the pass
    // count and `reached=` what can be decided now (it also needs a cold leg, or a HOP leg
    // under an explicit positive setting; pNP is on the RUN line).
    {
        const long int drCfg = (long)pa->OptimaDimReduce;
        const long int drEff = optima_dimreduce_passes( drCfg, (long)pm.L );
        const char* drGate = ( drCfg > 0 ) ? "EXPLICIT" : "OFF";
        // A warm leg never takes the cold-start path, and ROP (referenceMode) skips the
        // pre-solve entirely.
        const char* drReached = ( drEff <= 0 )      ? "no(off)"
                              : ( mode == 18 )      ? "no(ROP)"
                              : "maybe";
        // pa_OptimaEarlyStabilityAt, AUTO-gated on the presence of a multisite solid-solution
        // model (optima_earlystability_at()); the multisite phase count is printed as the gate input.
        const long int esCfg  = (long)pa->OptimaEarlyStabilityAt;
        const long int esMulti = optima_multisite_phase_count( pm.sMod, pm.FIs );
        // AUTO is leg-dependent, so the leg is printed as a gate input. It is derived from the
        // mode, not from pm.pNP: on HOP/SHP this header runs before the native leg, when pm.pNP
        // is still 0, while the Optima leg is warm. SOP, HOP and SHP have a warm Optima leg;
        // AOP and ROP are cold.
        const bool esWarm = ( mode == 14 || mode == 22 || mode == 26 );
        const long int esEff  = optima_earlystability_at( esCfg, esMulti, esWarm );
        const char* esGate = ( esCfg > 0 ) ? "EXPLICIT-CAP"
                           : ( esCfg < 0 ) ? "EXPLICIT-TREND"
                           : esWarm        ? "AUTO-WARM" : "AUTO-COLD";
        // A native AIA/SIA call never reaches either form.
        const char* esReached = ( esEff == 0 ) ? "no(off)"
                              : ( mode == 1 || mode == 5 ) ? "no(native)"
                              : "maybe";
        fprintf( ntf, "EFF  "
                 " pa_OptimaDimReduce_cfg=%ld pa_OptimaDimReduce_eff=%ld"
                 " dimreduce_gate=%s dimreduce_L=%ld dimreduce_minDC=%ld"
                 " dimreduce_reached=%s"
                 " pa_OptimaEarlyStabilityAt_cfg=%ld pa_OptimaEarlyStabilityAt_eff=%ld"
                 " earlystability_gate=%s earlystability_multisitePh=%ld"
                 " earlystability_autoCap=%ld earlystability_autoWarmCap=%ld"
                 " earlystability_warmLeg=%d earlystability_reached=%s"
                 " optima_netresume_eff=%d optima_netresume_src=%s"
                 " presolve_firstbudget_eff=%ld presolve_passbudget_full=%ld"
                 " pa_OptimaCallCap_cfg=%ld pa_OptimaCallCap_eff=%ld callcap_L=%ld"
                 " pa_OptimaStallWindow_eff=%ld stallwindow_warmLeg=%d"
                 " pa_OptimaTwinProbe_cfg=%ld pa_OptimaTwinProbe_eff=%ld\n",
                 drCfg, drEff, drGate, (long)pm.L,
                 -1L, drReached,
                 esCfg, esEff, esGate, esMulti,
                 (long)kOptimaEarlyStabilityAutoCap,
                 (long)kOptimaEarlyStabilityAutoWarmCap, (int)esWarm, esReached,
                 optima_net_resume_mode(),
                 std::getenv( "GEMS3K_OPTIMA_NET_RESUME" ) ? "env" : "default",
                 optima_presolve_pass_budget( (long)pa->OptimaPreSolveFirstIters, (long)pa->IIM, true ),
                 optima_presolve_pass_budget( (long)pa->OptimaPreSolveFirstIters, (long)pa->IIM, false ),
                 (long)pa->OptimaCallCap, optima_call_cap( (long)pa->OptimaCallCap, (long)pm.L ), (long)pm.L,
                 optima_stall_window( pa, esWarm ), (int)esWarm,
                 (long)pa->OptimaTwinProbe, esEff == 0 ? optima_twinprobe_at( pm, pa, esWarm || mode == 5, mode == 18 ) : 0L );
    }
    fflush( ntf );
}

// ---------------------------------------------------------------------------
// The outcome KEY - the regime the solve landed in
// ---------------------------------------------------------------------------
// Emitted once per GEM_run() call, after the dispatch: the present-phase name list with an
// order-independent 64-bit hash of it, pH, pe, ionic strength, and each present phase's
// amount and molar volume. Lets results be grouped by the assemblage they reached (e.g. to
// look up settings by regime). The fluid-root type of a cubic-EoS phase is not classified;
// the molar volume it would be derived from is emitted instead. No new MULTI or BASE_PARAM
// member.

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
// Report-only certificate instruments; see the declarations in ms_multi.h.

/// Separator-safe form of a species or phase name for a trace payload: the DECIDE records join
/// names with ',' inside fields separated by ' ', ':' and '=', and real names contain all four.
/// Same substitution as the KEY/CERT writers, kept separate so their output is unchanged.
std::string trace_safe_name( std::string s )
{
    while( !s.empty() && ( s.back() == ' ' || s.back() == '\t' || s.back() == '\0' ) ) s.pop_back();
    std::string t; bool sp = false;
    for( char c : s )
    {
        if( c == ' ' || c == '\t' ) { sp = true; continue; }
        if( sp && !t.empty() ) t += '_';
        sp = false;
        t += ( c == ',' || c == ':' || c == '=' ) ? '/' : c;
    }
    return t.empty() ? std::string( "-" ) : t;
}

/// Optima's free-dual search result for the CERT record - see the declaration.
static thread_local int native_cert_dualfree_resolved = -1;
void native_cert_dualfree_reset() { native_cert_dualfree_resolved = -1; }
void native_cert_dualfree_set( int resolved ) { native_cert_dualfree_resolved = resolved; }
int  native_cert_dualfree_get() { return native_cert_dualfree_resolved; }

/// Smallest eigenvalue of a small dense symmetric block, by cyclic Jacobi sweeps (the same
/// sweep, convergence test and rotation as ipm_optima.cpp's SymEigFloorInPlace(), which returns
/// the floored matrix instead). Returns false and leaves `lmin` (and `lmaxOut`, if given)
/// untouched if the rotations do not settle. `lmaxOut` (optional) returns the largest
/// eigenvalue, for a condition number.
static bool CertSymEigMin( std::vector<double> a, int n, double& lmin, double* lmaxOut = nullptr )
{
    if( n < 1 ) return false;
    const int maxSweeps = 60;
    bool converged = false;
    for( int sweep = 0; sweep < maxSweeps && !converged; sweep++ )
    {
        double off = 0.;
        for( int p = 0; p < n; p++ )
            for( int q = p+1; q < n; q++ )
                off += a[(size_t)p*n+q]*a[(size_t)p*n+q];
        double nrm = 0.;
        for( int i = 0; i < n*n; i++ ) nrm += a[(size_t)i]*a[(size_t)i];
        if( off <= 1e-24 * std::max( nrm, 1e-300 ) ) { converged = true; break; }
        for( int p = 0; p < n; p++ )
            for( int q = p+1; q < n; q++ )
            {
                const double apq = a[(size_t)p*n+q];
                if( fabs(apq) < 1e-300 ) continue;
                const double app = a[(size_t)p*n+p], aqq = a[(size_t)q*n+q];
                const double theta = ( aqq - app ) / ( 2.*apq );
                const double t = ( theta >= 0. ? 1. : -1. ) /
                                 ( fabs(theta) + sqrt( theta*theta + 1. ) );
                const double c = 1./sqrt( t*t + 1. ), sn = t*c;
                for( int k = 0; k < n; k++ )
                {
                    const double akp = a[(size_t)k*n+p], akq = a[(size_t)k*n+q];
                    a[(size_t)k*n+p] = c*akp - sn*akq;
                    a[(size_t)k*n+q] = sn*akp + c*akq;
                }
                for( int k = 0; k < n; k++ )
                {
                    const double apk = a[(size_t)p*n+k], aqk = a[(size_t)q*n+k];
                    a[(size_t)p*n+k] = c*apk - sn*aqk;
                    a[(size_t)q*n+k] = sn*apk + c*aqk;
                }
            }
    }
    if( !converged ) return false;
    lmin = a[0];
    double lmax = a[0];
    for( int i = 1; i < n; i++ )
    {
        lmin = std::min( lmin, a[(size_t)i*n+i] );
        lmax = std::max( lmax, a[(size_t)i*n+i] );
    }
    if( lmaxOut ) *lmaxOut = lmax;
    return true;
}

void TMultiBase::CertPrimalPotentials( std::vector<double>& F ) const
{
    // NaN marks a species whose potential is not computed here; an exact 0 is a real potential
    F.assign( (size_t)pm.L, std::numeric_limits<double>::quiet_NaN() );
    if( !pm.X || !pm.XF || !pm.G0 || !pm.fDQF || !pm.F0 || !pm.DCCW || !pm.L1 )
        return;

    // The phase loop of PrimalChemicalPotentials(), with its skip tests and its
    // NonLogTerm / logXw / logYFk bookkeeping kept as locals so no pm.* scalar moves.
    double NonLogTerm = 0., logXw = 0., logYFk = 0.;
    long int j = 0;
    for( long int k = 0; k < pm.FI; k++ )
    {
        const long int i = j + pm.L1[k];
        const double Yf = pm.XF[k];
        double YFk = 0.;
        if( pm.FIs && k < pm.FIs && pm.XFA )
            YFk = pm.XFA[k];

        if( pm.L1[k] == 1L && Yf < pm.PhMinM ) { j = i; continue; }
        if( Yf <= pm.DSM || ( pm.PHC[k] == PH_AQUEL &&
            ( Yf <= pm.DSM || pm.X[pm.LO] <= pm.XwMinM ) ) ) { j = i; continue; }
        if( Yf >= 1e6 ) { j = i; continue; }   // PrimalChemicalPotentials() throws here; a
                                               // report-only field skips the phase instead

        NonLogTerm = 0.;
        if( ( pm.PHC[k] == PH_AQUEL && YFk >= pm.XwMinM )
         || ( pm.PHC[k] == PH_SORPTION && YFk >= pm.ScMinM )
         || ( pm.PHC[k] == PH_POLYEL && YFk >= pm.ScMinM ) )
        {
            logXw = log( YFk );
            if( AqNonLogTerm( k ) )
                NonLogTerm = 1. - YFk / Yf;
        }
        if( pm.L1[k] > 1 )
            logYFk = log( Yf );

        for( ; j < i; j++ )
        {
            if( pm.X[j] < std::min( pm.DcMinM, pm.lowPosNum ) )
                continue;
            const double Gj = pm.G0[j] + pm.fDQF[j] + pm.F0[j];   // rebuilt, not pm.G[j]
            const double lx = log( pm.X[j] );
            switch( pm.DCCW[j] )
            {
              case DC_SINGLE:       F[(size_t)j] = Gj;                                       break;
              case DC_ASYM_SPECIES: F[(size_t)j] = Gj + lx - logXw + NonLogTerm;             break;
              case DC_ASYM_CARRIER: F[(size_t)j] = Gj + lx - logYFk + NonLogTerm + 1.0
                                                   - 1.0/( 1.0 - NonLogTerm );               break;
              case DC_SYMMETRIC:    F[(size_t)j] = Gj + lx - logYFk;                         break;
              default:              break;   // stays NaN: not scored
            }
        }
        j = i;
    }
}

/// Is species j scorable for the reduced-gradient tests - present at the answer, and with a
/// potential CertPrimalPotentials() actually filled in. A species left at NaN there is either
/// below pm.DcMinM or in a skipped phase, and its F carries no information.
static inline bool cert_species_scorable( const MULTI& pm, const std::vector<double>& F, long int j )
{
    return pm.X[j] > pm.DcMinM && std::isfinite( F[(size_t)j] );
}

/// The numerical floor on a species amount, as CalculateEquilibriumStateOptima() builds its
/// box lower bounds (optima_dc_floor).
static inline double cert_dc_floor( const MULTI& pm, const BASE_PARAM* pa )
{
    const double f = optima_dc_floor( pa );
    return std::max( f, pm.DcMinM );
}

/// The box a species sits in, as the Optima KKT check classifies it: 0 interior, -1 at the
/// lower bound, +1 at the upper bound, 2 degenerate (DUL <= DLL, a kinetically fixed species -
/// an equality constraint, no sign test). The lower-bound tolerance is the numerical floor
/// max(DLL, dcFloor), not pm.DcMinM, so a floor-pinned species is not read as interior.
static inline int cert_box_state( const MULTI& pm, long int j, double dcFloor )
{
    const double lo = pm.DLL ? pm.DLL[j] : 0.;
    const double hi = pm.DUL ? pm.DUL[j] : 1e6;
    const double tol = std::max( dcFloor, fabs(lo)*1e-6 );
    if( hi <= lo + tol )              return 2;
    if( pm.X[j] <= lo + tol )         return -1;
    if( pm.X[j] >= hi * ( 1.-1e-6 ) ) return 1;
    return 0;
}

double TMultiBase::CertKktMax( const std::vector<double>& F, long int& worstJ ) const
{
    worstJ = -1;
    if( !pm.X || !pm.A || !pm.U || pm.N <= 0 || (long int)F.size() != pm.L )
        return -1.;

    // pm.N, not pm.NR: NR drops the last IC row while the aqueous phase is absent, and the
    // Optima path's KKT check sums over all N rows, so one index set serves every mode.
    const double dcFloor = cert_dc_floor( pm, base_param() );
    double worst = -1.;
    for( long int j = 0; j < pm.L; j++ )
    {
        if( !cert_species_scorable( pm, F, j ) )
            continue;
        double s = F[(size_t)j];
        for( long int i = 0; i < pm.N; i++ )
            s -= pm.U[i] * pm.A[ i + j*pm.N ];
        double resid;
        switch( cert_box_state( pm, j, dcFloor ) )
        {
          case 2:  resid = 0.;                  break;   // degenerate box: unrestricted sign
          case -1: resid = std::max( -s, 0. );  break;   // at lower bound: s should be >= 0
          case 1:  resid = std::max(  s, 0. );  break;   // at upper bound: s should be <= 0
          default: resid = fabs( s );           break;   // interior: s should vanish
        }
        if( resid > worst ) { worst = resid; worstJ = j; }
    }
    return worst;
}

long int TMultiBase::CertDualFreeDirs( const std::vector<double>& F, long int& rank, long int& nIC, double* zzFree ) const
{
    if( zzFree ) *zzFree = -1.;
    rank = 0;
    nIC = pm.N;
    if( !pm.X || !pm.A || pm.N <= 0 || (long int)F.size() != pm.L )
        return -1;

    const long int N = pm.N;
    const double dcFloor = cert_dc_floor( pm, base_param() );
    std::vector<double> Q, r( (size_t)N );
    auto orthogonalize = [&]( const std::vector<double>& basis, long int nb ) {
        for( long int c = 0; c < nb; c++ )
        {
            double d = 0.;
            for( long int i = 0; i < N; i++ ) d += basis[(size_t)(c*N + i)] * r[(size_t)i];
            for( long int i = 0; i < N; i++ ) r[(size_t)i] -= d * basis[(size_t)(c*N + i)];
        }
        double nrm = 0.;
        for( long int i = 0; i < N; i++ ) nrm += r[(size_t)i] * r[(size_t)i];
        return sqrt( nrm );
    };
    for( long int j = 0; j < pm.L && rank < N; j++ )
    {
        if( !cert_species_scorable( pm, F, j ) )
            continue;
        if( cert_box_state( pm, j, dcFloor ) != 0 )   // only the INTERIOR species fix the dual
            continue;
        double nrm0 = 0.;
        for( long int i = 0; i < N; i++ ) { r[(size_t)i] = pm.A[ i + j*N ]; nrm0 += r[(size_t)i]*r[(size_t)i]; }
        nrm0 = sqrt( nrm0 );
        if( !( nrm0 > 0. ) ) continue;
        const double nrm = orthogonalize( Q, rank );
        if( nrm < 1e-8 * nrm0 ) continue;
        Q.resize( (size_t)((rank+1)*N) );
        for( long int i = 0; i < N; i++ ) Q[(size_t)(rank*N + i)] = r[(size_t)i] / nrm;
        rank++;
    }
    // How far the charge direction lies outside the span of the interior species: 0 when every free
    // direction leaves the charge potential alone (redox fixed), up to 1 when one moves it (redox free).
    if( zzFree && pm.E > 0 )
    {
        for( long int i = 0; i < N; i++ ) r[(size_t)i] = 0.;
        r[(size_t)(N - 1)] = 1.;
        *zzFree = orthogonalize( Q, rank );
    }
    return N - rank;
}

/// cond(M) = lambda_max/lambda_min of a small dense symmetric M, via CertSymEigMin(), set to
/// 1e300 when the sweep does not converge or either eigenvalue is non-positive (on a PSD Gram
/// that is rounding on a near-singular matrix: "no bound").
static double CertCondFromGram( const std::vector<double>& M, long int n )
{
    if( n <= 0 ) return 1e300;
    double lmin = 0., lmax = 0.;
    if( !CertSymEigMin( M, (int)n, lmin, &lmax ) ) return 1e300;
    if( !( lmin > 0. ) || !( lmax > 0. ) ) return 1e300;
    return std::min( lmax / lmin, 1e300 );
}

/// M rescaled by its own symmetric Jacobi diagonal, d_i = sqrt(M_ii) where M_ii > 0, else 1
/// (a structurally empty row is left undivided).
static std::vector<double> CertJacobiScale( const std::vector<double>& M, long int n )
{
    std::vector<double> d( (size_t)n, 1. );
    for( long int i = 0; i < n; i++ )
        if( M[(size_t)(i*n+i)] > 0. ) d[(size_t)i] = sqrt( M[(size_t)(i*n+i)] );
    std::vector<double> Ms( M.size() );
    for( long int i = 0; i < n; i++ )
        for( long int k = 0; k < n; k++ )
            Ms[(size_t)(i*n+k)] = M[(size_t)(i*n+k)] / ( d[(size_t)i] * d[(size_t)k] );
    return Ms;
}

void TMultiBase::CertRank( CertRankReport& r ) const
{
    r = CertRankReport();
    if( !pm.X || !pm.A || pm.N <= 0 )
        return;

    const long int N = pm.N;

    // Present species: pm.X[j] > pm.DcMinM (as in cert_species_scorable(), without its F test).
    std::vector<long int> presentIdx;
    presentIdx.reserve( (size_t)pm.L );
    for( long int j = 0; j < pm.L; j++ )
        if( pm.X[j] > pm.DcMinM ) presentIdx.push_back( j );
    const long int pres = (long int)presentIdx.size();

    r.of = N;
    r.pres = pres;
    if( pres <= 0 ) return;

    // Row scale for `rank` and `sv_ratio`: each IC row divided by its own max |entry| over the
    // present columns, so a trace IC's row does not read as dependent merely because it is
    // small. A row with no present column keeps scale 1.
    std::vector<double> rowScale( (size_t)N, 1. );
    for( long int i = 0; i < N; i++ )
    {
        double m = 0.;
        for( long int jc = 0; jc < pres; jc++ )
            m = std::max( m, fabs( pm.A[ i + presentIdx[(size_t)jc]*N ] ) );
        if( m > 0. ) rowScale[(size_t)i] = m;
    }

    // rank: modified Gram-Schmidt over the row-scaled present columns, with the same acceptance
    // test as CertDualFreeDirs(). That routine ranks the interior species, unscaled, to ask
    // whether the dual is fixed; this ranks every present species, row-scaled.
    {
        std::vector<double> Q, col( (size_t)N ), resid( (size_t)N );
        long int rank = 0;
        for( long int jc = 0; jc < pres && rank < N; jc++ )
        {
            const long int j = presentIdx[(size_t)jc];
            double nrm0 = 0.;
            for( long int i = 0; i < N; i++ )
            {
                col[(size_t)i] = pm.A[ i + j*N ] / rowScale[(size_t)i];
                nrm0 += col[(size_t)i]*col[(size_t)i];
            }
            nrm0 = sqrt( nrm0 );
            if( !( nrm0 > 0. ) ) continue;
            resid = col;
            for( long int c = 0; c < rank; c++ )
            {
                double d = 0.;
                for( long int i = 0; i < N; i++ ) d += Q[(size_t)(c*N+i)] * resid[(size_t)i];
                for( long int i = 0; i < N; i++ ) resid[(size_t)i] -= d * Q[(size_t)(c*N+i)];
            }
            double nrm = 0.;
            for( long int i = 0; i < N; i++ ) nrm += resid[(size_t)i]*resid[(size_t)i];
            nrm = sqrt( nrm );
            if( nrm < 1e-8 * nrm0 ) continue;
            Q.resize( (size_t)((rank+1)*N) );
            for( long int i = 0; i < N; i++ ) Q[(size_t)(rank*N+i)] = resid[(size_t)i] / nrm;
            rank++;
        }
        r.rank = rank;
    }

    // sv_ratio / sv_ratio_raw: sigma_min/sigma_max of A_present, scaled and raw, from the
    // eigenvalues of the N x N Gram A_present A_present^T (squared singular values).
    auto buildGram = [&]( bool scaled )
    {
        std::vector<double> M( (size_t)(N*N), 0. );
        for( long int jc = 0; jc < pres; jc++ )
        {
            const long int j = presentIdx[(size_t)jc];
            for( long int i = 0; i < N; i++ )
            {
                const double ai = pm.A[ i + j*N ] / ( scaled ? rowScale[(size_t)i] : 1. );
                if( ai == 0. ) continue;
                for( long int k = i; k < N; k++ )
                    M[(size_t)(i*N+k)] += ai * ( pm.A[ k + j*N ] / ( scaled ? rowScale[(size_t)k] : 1. ) );
            }
        }
        for( long int i = 0; i < N; i++ )
            for( long int k = 0; k < i; k++ )
                M[(size_t)(i*N+k)] = M[(size_t)(k*N+i)];
        return M;
    };
    {
        double lmin, lmax;
        if( CertSymEigMin( buildGram( true ), (int)N, lmin, &lmax ) && lmin >= 0. && lmax > 0. )
            r.sv_ratio = sqrt( lmin / lmax );
        if( CertSymEigMin( buildGram( false ), (int)N, lmin, &lmax ) && lmin >= 0. && lmax > 0. )
            r.sv_ratio_raw = sqrt( lmin / lmax );
    }

    // chg_res / chg_span: is the charge row, restricted to the present columns, already a linear
    // combination of the element rows over the same columns? Modified Gram-Schmidt over vectors
    // indexed by the present columns, same 1e-8 relative test, first charge row Z = N - E. Each
    // row is divided by the same rowScale[i] as above, so a trace IC's row is not swamped.
    const long int Z = N - pm.E;
    if( pm.E > 0 && Z > 0 )
    {
        std::vector<double> Q, col( (size_t)pres ), resid( (size_t)pres );
        long int erank = 0;
        for( long int i = 0; i < Z; i++ )
        {
            double nrm0 = 0.;
            for( long int jc = 0; jc < pres; jc++ )
            {
                col[(size_t)jc] = pm.A[ i + presentIdx[(size_t)jc]*N ] / rowScale[(size_t)i];
                nrm0 += col[(size_t)jc]*col[(size_t)jc];
            }
            nrm0 = sqrt( nrm0 );
            if( !( nrm0 > 0. ) ) continue;
            resid = col;
            for( long int c = 0; c < erank; c++ )
            {
                double d = 0.;
                for( long int jc = 0; jc < pres; jc++ ) d += Q[(size_t)(c*pres+jc)] * resid[(size_t)jc];
                for( long int jc = 0; jc < pres; jc++ ) resid[(size_t)jc] -= d * Q[(size_t)(c*pres+jc)];
            }
            double nrm = 0.;
            for( long int jc = 0; jc < pres; jc++ ) nrm += resid[(size_t)jc]*resid[(size_t)jc];
            nrm = sqrt( nrm );
            if( nrm < 1e-8 * nrm0 ) continue;
            Q.resize( (size_t)((erank+1)*pres) );
            for( long int jc = 0; jc < pres; jc++ ) Q[(size_t)(erank*pres+jc)] = resid[(size_t)jc] / nrm;
            erank++;
        }
        double cnrm0 = 0.;
        for( long int jc = 0; jc < pres; jc++ )
        {
            col[(size_t)jc] = pm.A[ Z + presentIdx[(size_t)jc]*N ] / rowScale[(size_t)Z];
            cnrm0 += col[(size_t)jc]*col[(size_t)jc];
        }
        cnrm0 = sqrt( cnrm0 );
        if( cnrm0 > 0. )
        {
            resid = col;
            for( long int c = 0; c < erank; c++ )
            {
                double d = 0.;
                for( long int jc = 0; jc < pres; jc++ ) d += Q[(size_t)(c*pres+jc)] * resid[(size_t)jc];
                for( long int jc = 0; jc < pres; jc++ ) resid[(size_t)jc] -= d * Q[(size_t)(c*pres+jc)];
            }
            double rnrm = 0.;
            for( long int jc = 0; jc < pres; jc++ ) rnrm += resid[(size_t)jc]*resid[(size_t)jc];
            r.chg_res = sqrt( rnrm ) / cnrm0;
        }
        else
            r.chg_res = 0.;   // charge row is identically zero over the present columns: trivially in span
        r.chg_span = ( r.chg_res < 1e-10 ) ? 1 : 0;
    }

    // cond_ipm / cond_mbr: condition number of A_p diag(w) A_p^T for the two weights the solver
    // stages apply - IPM's (WeightMultipliers(false)) and MBR's (WeightMultipliers(true)). A local
    // reconstruction of that function's arithmetic at pm.X[j], not a call to it and not a read of
    // pm.W[] (live solver scratch, which a report-only path must not write). The 1.34e120 clamp
    // and the "BOTH_LIM takes the min after squaring" rule for the MBR shape are the same.
    auto weightAt = [&]( long int j, bool square ) -> double
    {
        const char rlc = pm.RLC ? pm.RLC[j] : (char)NO_LIM;
        const double lo = pm.DLL ? pm.DLL[j] : 0.;
        const double hi = pm.DUL ? pm.DUL[j] : 0.;
        auto clampSq = []( double w )
        {
            if( fabs(w) > 1.34e120 ) w = signbit(w) ? -1.34e120 : 1.34e120;
            return w*w;
        };
        switch( rlc )
        {
          case UPPER_LIM:
          {
              const double w1 = hi - pm.X[j];
              return square ? clampSq( w1 ) : std::max( w1, 0. );
          }
          case BOTH_LIM:
          {
              const double w1 = pm.X[j] - lo;
              const double w2 = hi - pm.X[j];
              if( square ) return std::min( clampSq( w1 ), clampSq( w2 ) );
              const double w = std::min( w1, w2 );
              return w < 0. ? 0. : w;
          }
          case NO_LIM:
          case LOWER_LIM:
          default:
          {
              const double w1 = pm.X[j] - lo;
              return square ? clampSq( w1 ) : std::max( w1, 0. );
          }
        }
    };
    auto buildWeightedGram = [&]( bool square )
    {
        std::vector<double> M( (size_t)(N*N), 0. );
        for( long int jc = 0; jc < pres; jc++ )
        {
            const long int j = presentIdx[(size_t)jc];
            const double w = weightAt( j, square );
            if( w == 0. ) continue;
            for( long int i = 0; i < N; i++ )
            {
                const double ai = pm.A[ i + j*N ];
                if( ai == 0. ) continue;
                const double wai = w*ai;
                for( long int k = i; k < N; k++ )
                    M[(size_t)(i*N+k)] += wai * pm.A[ k + j*N ];
            }
        }
        for( long int i = 0; i < N; i++ )
            for( long int k = 0; k < i; k++ )
                M[(size_t)(i*N+k)] = M[(size_t)(k*N+i)];
        return M;
    };
    {
        const std::vector<double> Mi = buildWeightedGram( false );
        r.cond_ipm     = CertCondFromGram( Mi, N );
        r.cond_ipm_jac = CertCondFromGram( CertJacobiScale( Mi, N ), N );
        const std::vector<double> Mm = buildWeightedGram( true );
        r.cond_mbr     = CertCondFromGram( Mm, N );
        r.cond_mbr_jac = CertCondFromGram( CertJacobiScale( Mm, N ), N );
    }
}

double TMultiBase::CertCurvMin( long int& worstPhase, long int only )
{
    worstPhase = -1;
    const double kNone = 1e300;
    if( !pm.X || !pm.XF || !pm.L1 || pm.FIs <= 0 )
        return kNone;
    struct SmoothKeep { TMultiBase* m; std::vector<double> d; long int it; std::vector<long int> f;
        ~SmoothKeep() { m->smoothPrevD_ = d; m->smoothPrevIT_ = it; m->smoothFlips_ = f; } } smoothKeep{ this, smoothPrevD_, smoothPrevIT_, smoothFlips_ };

    // Restore by copy, not by recomputation: CalculateActivityCoefficients(LINK_UX_MODE) is not
    // idempotent (it accumulates pm.lnGmo and blends pm.F0 through the smoothing factor
    // pm.FitVar[3]), so re-running it at the original composition does not reproduce the state.
    // The refresh at the original X is still run to re-seed the TSolMod objects' own
    // composition; the arrays are then overwritten by the saved copies, so a later warm call
    // reads a bit-identical state.
    struct CertSave { double* p; std::vector<double> v; };
    std::vector<CertSave> saved;
    auto keep = [&saved]( double* p, long int n ) {
        if( p && n > 0 ) saved.push_back( { p, std::vector<double>( p, p + n ) } ); };
    keep( pm.X, pm.L );      keep( pm.XF, pm.FI );     keep( pm.XFA, pm.FIs );
    keep( pm.G, pm.L );      keep( pm.lnGam, pm.L );   keep( pm.lnGmo, pm.L );
    keep( pm.Gamma, pm.L );  keep( pm.F0, pm.L );      keep( pm.fDQF, pm.L );
    keep( pm.Wx, pm.L );     keep( pm.FitVar, 5 );
    const std::vector<double> Xsave( pm.X, pm.X + pm.L );
    auto restoreBase = [&saved]() {
        for( const CertSave& c : saved ) std::copy( c.v.begin(), c.v.end(), c.p ); };

    // Every FD column starts from the same base state, and F at the base is computed once:
    // CalculateActivityCoefficients(LINK_UX_MODE) is history-dependent, so the base is restored
    // between columns.
    std::vector<double> Fbase;
    CertPrimalPotentials( Fbase );

    double lmin = kNone;
    bool perturbed = false;
    try
    {
        long int p0 = 0;
        for( long int k = 0; k < pm.FIs; k++ )
        {
            const long int p1 = p0 + pm.L1[k];
            const long int nEnd = p1 - p0;
            // pm.LO is also 0 in a system without water, so the phase type is tested too
            const bool isAq = ( pm.LO >= p0 && pm.LO < p1 && pm.PHC[k] == PH_AQUEL );
            // pm.XF[k] > pm.DSM is the presence test the KEY record uses, so curv_min is scored
            // over the phases KEY calls present.
            if( isAq || nEnd <= 1 || p1 > pm.L || pm.XF[k] <= pm.DSM || ( only >= 0 && k != only ) ) { p0 = p1; continue; }

            // Present end-members only, on the same test as the pa_PhaseHessianFloor site.
            const double dcFloor = cert_dc_floor( pm, base_param() );
            double phTot = 0.;
            for( long int j = p0; j < p1; j++ ) phTot += std::max( pm.X[j], 0. );
            std::vector<long int> pres;
            for( long int j = p0; j < p1; j++ )
                if( pm.X[j] > std::max( dcFloor * 1e3, phTot * 1e-6 ) )
                    pres.push_back( j );
            const int nP = (int)pres.size();
            if( nP <= 1 ) { p0 = p1; continue; }

            std::vector<double> Fpert, fxx( (size_t)nP*nP, 0. );
            for( int c = 0; c < nP; c++ )
            {
                const long int jc = pres[(size_t)c];
                const double Xi = Xsave[(size_t)jc];
                const double h = fabs(Xi) * 1e-7;
                if( !( h > 0. ) ) continue;
                smoothPrevD_ = smoothKeep.d; smoothPrevIT_ = smoothKeep.it; smoothFlips_ = smoothKeep.f;   // every column starts from the same smoothing history
                pm.X[jc] = Xi + h;
                perturbed = true;
                TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
                CalculateActivityCoefficients( LINK_UX_MODE );
                CertPrimalPotentials( Fpert );
                for( int rr = 0; rr < nP; rr++ )
                    fxx[(size_t)rr*nP + c] = ( Fpert[(size_t)pres[(size_t)rr]]
                                             - Fbase[(size_t)pres[(size_t)rr]] ) / h;
                restoreBase();          // back to the exact base state before the next column
            }
            std::vector<double> blk( (size_t)nP*nP );
            for( int a = 0; a < nP; a++ )
                for( int b = 0; b < nP; b++ )
                    blk[(size_t)a*nP+b] = 0.5 * ( fxx[(size_t)a*nP+b] + fxx[(size_t)b*nP+a] );
            double lk = 0.;
            if( CertSymEigMin( blk, nP, lk ) && lk < lmin )
            {
                lmin = lk;
                worstPhase = k;
            }
            p0 = p1;
        }
    }
    catch( ... )
    {
        // A solution model that throws on a perturbed composition must not turn a completed
        // solve into a failed call (this runs after packDataBr()): report nothing and restore.
        lmin = kNone;
        worstPhase = -1;
    }

    if( perturbed )
    {
        // pm.X is at the base state here; the refresh re-seeds the TSolMod objects, whose own
        // internal composition no array copy can restore.
        restoreBase();
        try
        {
            TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
            CalculateActivityCoefficients( LINK_UX_MODE );   // re-seed the TSolMod objects
        }
        catch( ... ) { /* the copies below are what make the state exact */ }
        restoreBase();
    }
    return lmin;
}

double TMultiBase::CertStabTPD( long int& worstPhase, long int& nScanned, long int& nDisagree )
{
    worstPhase = -1; nScanned = 0; nDisagree = 0;
    const double kNone = 1e300, kTol = 1e-6;
    if( !pm.X || !pm.XF || !pm.L1 || !pm.U || !pm.A || !pm.lnGam || pm.FIs <= 0 )
        return kNone;
    const BASE_PARAM* pa = base_param();
    if( !pa || pa->StabTPD < 1 )
        return kNone;

    // The same save set and restore-by-copy as CertCurvMin().
    struct CertSave { double* p; std::vector<double> v; };
    std::vector<CertSave> saved;
    auto keep = [&saved]( double* p, long int n ) {
        if( p && n > 0 ) saved.push_back( { p, std::vector<double>( p, p + n ) } ); };
    keep( pm.X, pm.L );      keep( pm.XF, pm.FI );     keep( pm.XFA, pm.FIs );
    keep( pm.G, pm.L );      keep( pm.lnGam, pm.L );   keep( pm.lnGmo, pm.L );
    keep( pm.Gamma, pm.L );  keep( pm.F0, pm.L );      keep( pm.fDQF, pm.L );
    keep( pm.Wx, pm.L );     keep( pm.FitVar, 5 );
    auto restoreBase = [&saved]() {
        for( const CertSave& c : saved ) std::copy( c.v.begin(), c.v.end(), c.p ); };

    const double dcFloor = cert_dc_floor( pm, pa );
    const long int N = pm.N;
    double sumXF = 0.;
    for( long int k = 0; k < pm.FI; k++ ) sumXF += std::max( pm.XF[k], 0. );
    double worst = kNone;
    bool perturbed = false;
    long int p0 = 0;
    for( long int k = 0; k < pm.FIs; k++ )
    {
        const long int p1 = p0 + pm.L1[k];
        const long int n = pm.L1[k];
        const char ph = pm.PHC[k];
        if( n <= 1 || p1 > pm.L || ph == PH_AQUEL || ph == PH_SORPTION || ph == PH_POLYEL
            || ph == PH_ADSORPT || ph == PH_IONEX ) { p0 = p1; continue; }
        double xmax = 0.;
        for( long int j = p0; j < p1; j++ ) xmax = std::max( xmax, pm.X[j] );
        // A trace phase counts as absent too: a phase holding under 1e-6 of the system's total
        // phase amount carries no material share.
        const bool absent = pm.XF[k] <= pm.DSM || xmax <= dcFloor * 1e3 || pm.XF[k] < 1e-6 * sumXF;
        if( !absent ) { p0 = p1; continue; }

        std::vector<double> c0( (size_t)n );
        for( long int j = p0; j < p1; j++ )
        {
            double au = 0.;
            for( long int i = 0; i < N; i++ ) au += pm.A[ i + j*N ] * pm.U[i];
            c0[(size_t)(j-p0)] = au - ( pm.G0[j] + pm.fDQF[j] );
        }
        // TPD(y) = sum_j y_j (ln y_j + lnGam_j(y) - c_j), recorded at every composition evaluated
        // (starts and substitution iterates alike). A negative value anywhere certifies that the
        // phase lowers G; no stationarity is needed.
        double tpdMin = 1e300;
        // lnTM(y) and the substitution step W(y)/sum W(y); the phase is put at 1 mol so every
        // presence gate inside CalculateActivityCoefficients() passes.
        auto evalY = [&]( const std::vector<double>& y, std::vector<double>& ynew ) -> double {
            restoreBase();
            perturbed = true;
            for( long int j = p0; j < p1; j++ ) pm.X[j] = std::max( y[(size_t)(j-p0)], 1e-300 );
            TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
            CalculateActivityCoefficients( LINK_UX_MODE );
            double mx = -1e300;
            std::vector<double> lw( (size_t)n );
            for( long int a = 0; a < n; a++ )
            {
                lw[(size_t)a] = c0[(size_t)a] - pm.lnGam[p0+a];
                mx = std::max( mx, lw[(size_t)a] );
            }
            double s = 0.;
            for( double v : lw ) s += exp( v - mx );
            ynew.resize( (size_t)n );
            for( long int a = 0; a < n; a++ ) ynew[(size_t)a] = exp( lw[(size_t)a] - mx ) / s;
            double tpd = 0.;
            for( long int a = 0; a < n; a++ )
                if( y[(size_t)a] > 0. ) tpd += y[(size_t)a] * ( log( y[(size_t)a] ) - lw[(size_t)a] );
            tpdMin = std::min( tpdMin, tpd );
            return mx + log( s );
        };
        std::vector<double> y0( (size_t)n, 1.0 / n ), tmp;
        double s0 = 0.;
        for( long int j = p0; j < p1; j++ ) s0 += std::max( pm.X[j], 0. );
        if( s0 > 0. )
            for( long int j = p0; j < p1; j++ ) y0[(size_t)(j-p0)] = std::max( pm.X[j], 0. ) / s0;
        try
        {
            (void)evalY( y0, tmp );
            std::vector<std::vector<double>> starts;
            for( long int a = 0; a < n; a++ )
            {
                std::vector<double> v( (size_t)n, 1e-6 / std::max( 1L, n - 1 ) );
                v[(size_t)a] = 1. - 1e-6;
                starts.push_back( v );
            }
            {
                const double mx = *std::max_element( c0.begin(), c0.end() );
                double s = 0.;
                std::vector<double> v( (size_t)n );
                for( long int a = 0; a < n; a++ ) { v[(size_t)a] = exp( c0[(size_t)a] - mx ); s += v[(size_t)a]; }
                for( double& x : v ) x /= s;
                starts.push_back( v );
            }
            starts.push_back( y0 );
            // Denser starts: the centroid, a 19-point grid for a binary, edge midpoints (capped at
            // 64 starts) otherwise.
            starts.push_back( std::vector<double>( (size_t)n, 1.0 / n ) );
            if( n == 2 )
                for( int g = 1; g < 20; g++ ) starts.push_back( { g / 20., 1. - g / 20. } );
            else
                for( long int a = 0; a < n && starts.size() < 64; a++ )
                    for( long int b2 = a + 1; b2 < n && starts.size() < 64; b2++ )
                    {
                        std::vector<double> v( (size_t)n, 1e-6 ); v[(size_t)a] = 0.5; v[(size_t)b2] = 0.5;
                        double t = 0.; for( double x : v ) t += x; for( double& x : v ) x /= t;
                        starts.push_back( v );
                    }
            for( auto y : starts )
            {
                double lt = 0.;
                bool conv = false;
                for( int it = 0; it < 300; it++ )
                {
                    lt = evalY( y, tmp );
                    double d = 0.;
                    for( long int a = 0; a < n; a++ ) d = std::max( d, fabs( tmp[(size_t)a] - y[(size_t)a] ) );
                    y = tmp;
                    if( d < 1e-11 ) { conv = true; break; }
                }
                (void)conv; (void)lt;
            }
            nScanned++;
            if( tpdMin < 1e300 )
            {
                if( tpdMin < worst ) { worst = tpdMin; worstPhase = k; }
                // Disagreement against the solver's own single-point index (pm.Falp, log10; <= 0
                // reads "stable"). StabilityIndexes() writes the sentinel -1 for a zero-amount
                // non-ideal phase, which also reads "stable".
                const double falp = pm.Falp ? pm.Falp[k] : 0.;
                if( falp <= kTol && tpdMin < -kTol ) nDisagree++;
            }
        }
        catch( ... ) { /* a model that throws at a trial composition is skipped, never fatal */ }
        restoreBase();
        p0 = p1;
    }
    if( perturbed )
    {
        try
        {
            TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
            CalculateActivityCoefficients( LINK_UX_MODE );   // re-seed the TSolMod objects
        }
        catch( ... ) {}
        restoreBase();
    }
    return worst;
}

// A solid or liquid mixture with a built-in model can be evaluated alone: only its own model sees the trial composition.
bool TMultiBase::PhaseModelAlone( long int k ) const
{
    const char phc = pm.PHC[k], smod = pm.sMod[k][SPHAS_TYP];
    return phSolMod && phSolMod[k] && pm.sMod[k][SGM_MODE] == SM_STNGAM
        && ( phc == PH_LIQUID || phc == PH_SIMELT || phc == PH_SINCOND || phc == PH_SINDIS || phc == PH_HCARBL )
        && ( smod == SM_IDEAL || smod == SM_BERMAN || smod == SM_CEF || smod == SM_MBW || smod == SM_REDKIS || smod == SM_MARGB
             || smod == SM_MARGT || smod == SM_GUGGENM || smod == SM_VANLAAR || smod == SM_REGULAR || smod == SM_NRTLLIQ
             || smod == SM_WILSLIQ );
}

// An absent mixed phase has no composition of its own, so StabilityIndexes() cannot know its
// activity coefficients: on a cold start it writes -1, and on a warm start it may use 1 for every
// coefficient. Here the composition and the coefficients are repeated until they agree, and the
// index is log10 of the sum of a_j / gamma_j there. Every composition tried gives a valid lower
// bound, so the best one seen is kept if the repeat does not settle.
// In plain words: gives a missing mixed phase a real saturation index, not a placeholder.
static thread_local double s_absentBelow = -1.;   // WarmAbsentSolutionCheck(): absent threshold after an Optima answer

// Calls f( array, length ) for each input of ReportAbsentPhaseIndexes() that can change between two calls.
template<class F> static void forAbsentIndexInputs( const MULTI& pm, F&& f )
{
    f( pm.X, pm.L ); f( pm.XF, pm.FI ); f( pm.U, pm.N ); f( pm.Falp, pm.FI ); f( pm.Gamma, pm.L );
    f( pm.G0, pm.L ); f( pm.fDQF, pm.L ); f( pm.DUL, pm.L ); f( &pm.Tc, 1 ); f( &pm.Pc, 1 ); f( &pm.DSM, 1 );
}

// True if the inputs are byte for byte the ones kept by absentIndexKeep(); a missing array counts as length -1.
bool TMultiBase::absentIndexSame() const
{
    if( !absentIdxValid_ || absentIdxBelow_ != s_absentBelow )
        return false;
    const std::vector<double>& v = absentIdxState_;
    size_t q = 0;
    bool same = true;
    forAbsentIndexInputs( pm, [&]( const double* p, long int n ) {
        if( !same ) return;
        const long int m = p ? std::max( n, 0L ) : -1;
        if( q >= v.size() || v[q] != (double)m ) { same = false; return; }
        q++;
        if( m <= 0 ) return;
        if( q + (size_t)m > v.size() || std::memcmp( v.data() + q, p, (size_t)m * sizeof( double ) ) != 0 ) { same = false; return; }
        q += (size_t)m; } );
    return same && q == v.size();
}

// Keeps a copy of the inputs that the current indexes belong to.
void TMultiBase::absentIndexKeep()
{
    absentIdxState_.clear();
    forAbsentIndexInputs( pm, [this]( const double* p, long int n ) {
        const long int m = p ? std::max( n, 0L ) : -1;
        absentIdxState_.push_back( (double)m );
        if( m > 0 ) absentIdxState_.insert( absentIdxState_.end(), p, p + m ); } );
    absentIdxBelow_ = s_absentBelow;
    absentIdxValid_ = true;
}

long int TMultiBase::ReportAbsentPhaseIndexes()
{
    if( !pm.X || !pm.XF || !pm.XFA || !pm.L1 || !pm.U || !pm.A || !pm.lnGam || !pm.Falp
        || !pm.G0 || !pm.fDQF || pm.FIs <= 0 )
        return 0;
    const long int N = pm.N;
    // Which phases need it
    std::vector<char> need( (size_t)pm.FIs, 0 );
    bool any = false;
    for( long int k = 0, p0 = 0; k < pm.FIs; p0 += pm.L1[k], k++ )
    {
        const long int n = pm.L1[k], p1 = p0 + n;
        const char ph = pm.PHC[k];
        if( n <= 1 || p1 > pm.L || ph == PH_AQUEL || ph == PH_SORPTION || ph == PH_POLYEL
            || ph == PH_ADSORPT || ph == PH_IONEX )
            continue;
        if( pm.sMod[k][SGM_MODE] == SM_IDEAL || pm.sMod[k][SPHAS_TYP] == SM_IDEAL )
            continue;
        if( !( pm.XF[k] <= ( s_absentBelow < 0. ? pm.DSM : s_absentBelow ) ) )
            continue;
        bool allOne = true;
        for( long int j = p0; j < p1; j++ )
            if( std::fabs( pm.Gamma[j] - 1. ) > 1e-12 ) { allOne = false; break; }
        if( std::fabs( pm.Falp[k] + 1. ) < 1e-12 || allOne )
        { need[(size_t)k] = 1; any = true; }
    }
    if( !any )
        return 0;
    // the same inputs as the last call: its indexes are still in pm.Falp
    if( absentIndexSame() )
        return 0;
    struct KeepState { TMultiBase& m; ~KeepState() { m.absentIndexKeep(); } } keepState{ *this };

    struct Save { double* p; std::vector<double> v; };
    std::vector<Save> saved;
    auto keep = [&saved]( double* p, long int m ) { if( p && m > 0 ) saved.push_back( { p, std::vector<double>( p, p + m ) } ); };
    keep( pm.X, pm.L );      keep( pm.XF, pm.FI );     keep( pm.XFA, pm.FIs );
    keep( pm.G, pm.L );      keep( pm.lnGam, pm.L );   keep( pm.lnGmo, pm.L );
    keep( pm.Gamma, pm.L );  keep( pm.F0, pm.L );      keep( pm.fDQF, pm.L );
    keep( pm.Wx, pm.L );     keep( pm.FitVar, 5 );
    auto restoreBase = [&saved]() { for( const Save& c : saved ) std::copy( c.v.begin(), c.v.end(), c.p ); };

    // At most this many activity-coefficient evaluations per call, shared evenly by the phases still to do;
    // the best value found is kept.
    const long int kEvalBudget = 600;
    long int evals = 0, nLeft = 0;
    for( char f : need ) nLeft += f;
    long int nDone = 0;
    for( long int k = 0, p0 = 0; k < pm.FIs; p0 += pm.L1[k], k++ )
    {
        if( !need[(size_t)k] ) continue;
        const long int phaseEnd = evals + std::max( 1L, ( kEvalBudget - evals ) / nLeft-- );
        const long int n = pm.L1[k], p1 = p0 + n;
        const double was = pm.Falp[k];
        std::vector<double> c0( (size_t)n );
        for( long int j = p0; j < p1; j++ )
        {
            double au = 0.;
            for( long int i = 0; i < N; i++ ) au += pm.A[ i + j*N ] * pm.U[i];
            c0[(size_t)(j-p0)] = au - ( pm.G0[j] + pm.fDQF[j] );
        }
        double best = -1e300;
        // a member switched off by its upper limit (DUL <= 0) stays at a negligible fraction in every trial composition
        std::vector<char> off( (size_t)n, 0 );
        bool anyOff = false, anyOn = false;
        for( long int a = 0; a < n; a++ )
        {   off[(size_t)a] = pm.DUL && pm.DUL[p0+a] <= 0.;
            if( off[(size_t)a] ) anyOff = true; else anyOn = true; }
        if( !anyOn ) continue;
        auto clampOff = [&]( std::vector<double>& v ) {
            if( !anyOff ) return;
            double t = 0.;
            for( long int a = 0; a < n; a++ ) { if( off[(size_t)a] ) v[(size_t)a] = 1e-30; t += v[(size_t)a]; }
            for( double& x : v ) x /= t; };
        try
        {
            // Starts: the ideal-activity guess, the centroid and each corner. Half steps, so a two-cycle settles.
            // the largest exponent over the members that can form, so their weights cannot all underflow to zero
            double mx0 = -1e300;
            for( long int a = 0; a < n; a++ ) if( !off[(size_t)a] ) mx0 = std::max( mx0, c0[(size_t)a] );
            std::vector<std::vector<double>> starts;
            {
                std::vector<double> v( (size_t)n ); double s0 = 0.;
                for( long int a = 0; a < n; a++ ) { v[(size_t)a] = off[(size_t)a] ? 0. : exp( c0[(size_t)a] - mx0 ); s0 += v[(size_t)a]; }
                for( double& x : v ) x /= s0;
                starts.push_back( v );
            }
            starts.push_back( std::vector<double>( (size_t)n, 1.0 / n ) );
            for( long int a = 0; a < n && n <= 12; a++ )
            {
                std::vector<double> v( (size_t)n, 1e-6 / ( n - 1 ) );
                v[(size_t)a] = 1. - 1e-6;
                starts.push_back( v );
            }
            for( auto& v : starts ) clampOff( v );
            std::vector<double> lw( (size_t)n );
            const bool alone = PhaseModelAlone( k );
            const char smod = pm.sMod[k][SPHAS_TYP];
            // pa_IpmWarmAbsent 2: a phase of two or three members is first scanned on a grid, one evaluation per point; the best
            // point leads the starts (the iterated starts can use up the budget in a two-cycle and miss a minimum between them).
            // A three-member grid includes its edges (one member at 1e-12), where the minimum can lie; the corners are starts already.
            if( base_param()->IpmWarmAbsent >= 2 && ( n == 2 || n == 3 ) && alone )
            {
                const int g = n == 2 ? 20 : 8;
                double bestG = 1e300; std::vector<double> yBest;
                for( int i1 = ( n == 3 ? 0 : 1 ); i1 <= ( n == 3 ? g : g - 1 ); i1++ )
                    for( int i2 = 0; i2 <= ( n == 3 ? g - i1 : 0 ); i2++ )
                    {
                        std::vector<double> v( (size_t)n );
                        v[0] = (double)i1 / g;
                        if( n == 2 ) v[1] = 1. - v[0];
                        else
                        {
                            const int i3 = g - i1 - i2;
                            if( ( i1 == g ) || ( i2 == g ) || ( i3 == g ) ) continue;   // a corner
                            v[1] = (double)i2 / g; v[2] = (double)i3 / g;
                            double t = 0.;
                            for( double& x : v ) { x = std::max( x, 1e-12 ); t += x; }
                            for( double& x : v ) x /= t;
                        }
                        clampOff( v );
                        restoreBase();
                        for( long int a = 0; a < n; a++ ) { pm.Wx[p0+a] = v[(size_t)a]; pm.lnGam[p0+a] = 0.; }
                        SolModActCoeff( k, smod );
                        evals++;
                        double tpd = 0.;
                        for( long int a = 0; a < n; a++ ) tpd += v[(size_t)a] * ( log( v[(size_t)a] ) + pm.lnGam[p0+a] - c0[(size_t)a] );
                        best = std::max( best, -tpd );
                        if( tpd < bestG ) { bestG = tpd; yBest = v; }
                    }
                // Refine the best grid point: move one member against another in steps 1/16 .. 1/1024, keep each gain.
                // A member does not go below 1e-12, so the search can follow an edge.
                for( double step = 1. / 16.; !yBest.empty() && step > 1. / 1500. && evals < phaseEnd; step *= 0.5 )
                {
                    bool moved = true;
                    while( moved && evals < phaseEnd )
                    {
                        moved = false;
                        for( long int a = 0; a < n && !moved; a++ )
                            for( long int b = 0; b < n && !moved; b++ )
                            {
                                if( a == b || yBest[(size_t)b] <= 1e-12 || off[(size_t)a] ) continue;
                                std::vector<double> v = yBest;
                                const double dx = std::min( step, v[(size_t)b] - 1e-12 );
                                v[(size_t)a] += dx; v[(size_t)b] -= dx;
                                restoreBase();
                                for( long int q = 0; q < n; q++ ) { pm.Wx[p0+q] = v[(size_t)q]; pm.lnGam[p0+q] = 0.; }
                                SolModActCoeff( k, smod );
                                evals++;
                                double tpd = 0.;
                                for( long int q = 0; q < n; q++ ) tpd += v[(size_t)q] * ( log( v[(size_t)q] ) + pm.lnGam[p0+q] - c0[(size_t)q] );
                                best = std::max( best, -tpd );
                                if( tpd < bestG - 1e-15 ) { bestG = tpd; yBest = v; moved = true; }
                            }
                    }
                }
                if( !yBest.empty() ) starts.insert( starts.begin(), yBest );
            }
            for( std::vector<double> y : starts )
                for( int it = 0; it < 100 && evals < phaseEnd; it++, evals++ )
                {
                    restoreBase();
                    if( alone )
                    {
                        for( long int a = 0; a < n; a++ ) { pm.Wx[p0+a] = std::max( y[(size_t)a], 1e-300 ); pm.lnGam[p0+a] = 0.; }
                        SolModActCoeff( k, smod );
                    }
                    else
                    {
                        for( long int j = p0; j < p1; j++ ) pm.X[j] = std::max( y[(size_t)(j-p0)], 1e-300 );
                        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
                        CalculateActivityCoefficients( LINK_UX_MODE );
                    }
                    double mx = -1e300;
                    for( long int a = 0; a < n; a++ )
                    {   lw[(size_t)a] = c0[(size_t)a] - pm.lnGam[p0+a];
                        if( !off[(size_t)a] ) mx = std::max( mx, lw[(size_t)a] ); }   // over the members that can form
                    double s = 0., tpd = 0.;
                    for( long int a = 0; a < n; a++ ) if( !off[(size_t)a] ) s += exp( lw[(size_t)a] - mx );
                    for( long int a = 0; a < n; a++ )
                        if( y[(size_t)a] > 0. ) tpd += y[(size_t)a] * ( log( y[(size_t)a] ) - lw[(size_t)a] );
                    best = std::max( best, -tpd );
                    double d = 0.;
                    for( long int a = 0; a < n; a++ )
                    {
                        const double yn = off[(size_t)a] ? 1e-30 : exp( lw[(size_t)a] - mx ) / s;
                        d = std::max( d, std::fabs( yn - y[(size_t)a] ) );
                        y[(size_t)a] = 0.5 * ( y[(size_t)a] + yn );
                    }
                    if( d < 1e-9 ) break;
                }
        }
        catch( ... ) { best = -1e300; }   // a model that throws at a trial composition keeps the old index
        restoreBase();
        if( best > -1e299 )
        {
            pm.Falp[k] = best / lg_to_ln;
            nDone++;
            native_trace_decide( "phindex-ownx phase=%ld was=%.6g now=%.8g", (long)k, was, pm.Falp[k] );
            ipm_logger->debug( "Stability index of absent phase {} from its own composition: {:.6g} (was {:.6g})",
                               char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ), pm.Falp[k], was );
        }
    }
    try
    {   // re-seed the TSolMod objects, as CertStabTPD() does
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
        CalculateActivityCoefficients( LINK_UX_MODE );
    }
    catch( ... ) {}
    restoreBase();
    return nDone;
}

// The composition search of CertStabTPD() for one absent non-ideal phase k (species p0 ..
// p0+L1[k]-1): returns min TPD (RT per mole of phase; < 0: the phase lowers G against the
// current dual pm.U) and the composition where it was found. Used by the TPD acceptance of the
// Optima path, the column-generation seed, and by PhaseSelectionSpeciationCleanup() when
// GEMS3K_NATIVE_TPD_INSERT is set (in place of the single-point index Falp). Same
// save/restore-by-copy as CertStabTPD(); returns 1e300 if the model throws or nothing was
// evaluated.
// In plain words: searches for the composition at which a missing mixed phase would be most
// stable, and says whether it should form.
// pa_OptimaLevelStart: set while the leveled start is certified; widens the composition search.
thread_local SolverWork g_solverWork;
thread_local unsigned long g_balanceQrEpoch = 1;   // raised at each native solve; keys the balance-step QR factor
thread_local bool g_tpdStrongSearch = false;
thread_local bool g_tpdTrialThrew = false;   // the last NativeTpdPhase() stopped on an error in a trial composition
// pa_IpmLevelStart: set when this call's native start came from the leveled solution; the second flag turns the start off for a retry.
thread_local bool g_ipmLevelUsed = false;
thread_local bool g_ipmNoProgArmed = false;   // pa_IpmNoProgress: set by the caller where the Optima finish follows
thread_local bool g_ipmNoProgFired = false;   // pa_IpmNoProgress stopped the loop in this call
thread_local bool g_ipmLevelOff = false;
void TMultiBase::RefreshFromAmounts()
{
    // The activities are those of the amounts alone: smoothing would blend in the previous state's potentials.
    struct NoSmoothing { bool& f; bool prev; NoSmoothing( bool& ff ) : f( ff ), prev( ff ) { f = true; } ~NoSmoothing() { f = prev; } }
        noSmoothing( optima_disable_smoothing );
    for( long int j = 0; j < pm.L; j++ ) pm.X[j] = pm.Y[j];
    TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
    TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
    CalculateActivityCoefficients( LINK_UX_MODE );
    CalculateConcentrations( pm.X, pm.XF, pm.XFA );
    // TotalGibbsEnergy() writes pm.X/XF/XFA, so they are kept by copy
    std::vector<double> Xs( pm.X, pm.X + pm.L ), XFs( pm.XF, pm.XF + pm.FI ), XFAs( pm.XFA, pm.XFA + pm.FIs );
    pm.FX = TotalGibbsEnergy();
    std::copy( Xs.begin(), Xs.end(), pm.X );
    std::copy( XFs.begin(), XFs.end(), pm.XF );
    std::copy( XFAs.begin(), XFAs.end(), pm.XFA );
}

// True if two solution phases have the same mixing model: model code, dimensions, interaction parameters, site data and DQF terms.
bool TMultiBase::SameSolutionModel( long int a, long int b ) const
{
    const long int n = pm.L1[a];
    if( n != pm.L1[b] || std::memcmp( pm.sMod[a], pm.sMod[b], sizeof( pm.sMod[a] ) ) != 0 )
        return false;
    for( int q = 0; q < 3; q++ )
        if( pm.LsMod[a*3+q] != pm.LsMod[b*3+q] || pm.LsMdc[a*3+q] != pm.LsMdc[b*3+q] )
            return false;
    if( pm.LsMdc2 && pm.LsMdc2[a*3] != pm.LsMdc2[b*3] )
        return false;
    // first index of the parameter blocks of a phase, as CalculateActivityCoefficients() counts them
    struct Block { long int ip = 0, jp = 0, jd = 0, jq = 0, jm = 0; };
    auto blockOf = [this]( long int phase ) {
        Block s;
        for( long int k = 0; k < phase; k++ )
        {
            if( pm.L1[k] == 1 && !( pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_PLASMA || pm.PHC[k] == PH_FLUID ) )
                continue;
            s.ip += pm.LsMod[k*3]*pm.LsMod[k*3+1];
            s.jp += pm.LsMod[k*3]*pm.LsMod[k*3+2];
            s.jd += pm.LsMdc[k*3]*pm.L1[k];
            if( pm.LsMdc2 ) s.jq += pm.LsMdc2[k*3]*pm.L1[k];
            s.jm += pm.LsMdc[k*3+1]*pm.LsMdc[k*3+2]*pm.L1[k];
        }
        return s; };
    const Block A = blockOf( a ), B = blockOf( b );
    auto same = []( const double* v, long int i, long int j, long int m ) {
        for( long int q = 0; v && q < m; q++ )
            if( !( std::fabs( v[i+q] - v[j+q] ) <= 1e-12 * ( 1. + std::fabs( v[i+q] ) ) ) )
                return false;
        return true; };
    const long int nIP = pm.LsMod[a*3]*pm.LsMod[a*3+1];
    for( long int q = 0; q < nIP; q++ )
        if( pm.IPx[A.ip+q] != pm.IPx[B.ip+q] )
            return false;
    return same( pm.PMc, A.jp, B.jp, pm.LsMod[a*3]*pm.LsMod[a*3+2] )
        && same( pm.DMc, A.jd, B.jd, pm.LsMdc[a*3]*n )
        && same( pm.MoiSN, A.jm, B.jm, pm.LsMdc[a*3+1]*pm.LsMdc[a*3+2]*n )
        && ( !pm.LsMdc2 || same( pm.DQFc, A.jq, B.jq, pm.LsMdc2[a*3]*n ) );
}

/// pa_OptimaTwinLabel: for two present copies of one solid solution that are the same in every input (end-members
/// in the same order, standard energies, bounds, model code and parameters), puts each composition into the copy
/// whose major end-members (class M) it holds most of. Only amounts move, so G does not change.
long int TMultiBase::OptimaTwinLabel( bool nativeCall )
{
    const long int mode = nativeCall ? ( base_param()->IpmTwinLabel > 0 ? 2 : 0 ) : base_param()->OptimaTwinLabel;
    if( mode <= 0 || pm.FIs < 2 || !pm.X || !pm.Y || !pm.DCC )
        return 0;
    const std::vector<char> twin = PhaseHessianTwins();
    if( twin.size() != (size_t)pm.FIs )
        return 0;
    const long int N = pm.N, FIs = pm.FIs;
    std::vector<long int> st( (size_t)FIs + 1, 0 );   // first species of each phase
    for( long int k = 0; k < FIs; k++ ) st[(size_t)k+1] = st[(size_t)k] + pm.L1[k];
    auto isMajor = [&]( long int j ) { return pm.DCC[j] == DC_SOL_MAJOR || pm.DCC[j] == DC_SOL_MAJDEP; };
    auto same = []( double x, double y ) { return std::fabs( x - y ) <= 1e-12 * ( 1. + std::fabs( x ) ); };
    // present: above 1e-9 of the system total, as in WarmTwinSplitCheck() and WarnCollapsedTwins()
    double sysTot = 0.;
    for( long int j = 0; j < pm.L; j++ ) sysTot += std::max( pm.X[j], 0. );
    const double presentMin = 1e-9 * sysTot;
    long int nSwap = 0;
    std::vector<char> used( (size_t)FIs, 0 );
    for( long int a = 0; a < FIs; a++ )
        for( long int b = a+1; b < FIs; b++ )
        {
            const long int n = pm.L1[a];
            if( !twin[(size_t)a] || !twin[(size_t)b] || used[(size_t)a] || used[(size_t)b] || n != pm.L1[b] || n < 2
                || st[(size_t)b+1] > pm.L || pm.PHC[a] != pm.PHC[b] )
                continue;
            const long int ja = st[(size_t)a], jb = st[(size_t)b];
            bool ok = SameSolutionModel( a, b );
            for( long int i = 0; i < n && ok; i++ )
            {
                for( long int r = 0; r < N && ok; r++ ) ok = pm.A[ r + (ja+i)*N ] == pm.A[ r + (jb+i)*N ];
                ok = ok && same( pm.G0[ja+i], pm.G0[jb+i] ) && same( pm.DUL[ja+i], pm.DUL[jb+i] ) && same( pm.DLL[ja+i], pm.DLL[jb+i] )
                     && ( !pm.lnGmM || same( pm.lnGmM[ja+i], pm.lnGmM[jb+i] ) )   // the fixed energy corrections stay with each species
                     && ( pm.DUL[ja+i] > 0. ) == ( pm.DUL[jb+i] > 0. ) && ( pm.DLL[ja+i] > 0. ) == ( pm.DLL[jb+i] > 0. );   // a switched-off member matches only a switched-off one
            }
            if( !ok )
                continue;
            // a copy parked at its floor is absent; its amounts must not move into the present copy (mode 2 then
            // treats it as the absent copy)
            const bool parkA = PhaseFloorParked( a ), parkB = PhaseFloorParked( b );
            if( ( parkA && parkB ) || ( mode < 2 && ( parkA || parkB ) ) )
                continue;
            double ta = 0., tb = 0.;
            for( long int i = 0; i < n; i++ ) { ta += std::max( pm.X[ja+i], 0. ); tb += std::max( pm.X[jb+i], 0. ); }
            bool pa = ta > presentMin && !parkA, pb = tb > presentMin && !parkB;
            // mode 2: also when only one copy holds the phase (which copy it is would otherwise depend on the path);
            // then a copy counts as present above the phase-presence limit pm.DSM, as in phase selection
            if( !( pa && pb ) && mode >= 2 )
            {
                pa = ta > pm.DSM && !parkA; pb = tb > pm.DSM && !parkB;
                if( pa && pb ) continue;   // both present only below presentMin: left as they are
            }
            if( !( pa && pb ) && !( mode >= 2 && ( pa || pb ) ) )
                continue;
            used[(size_t)a] = used[(size_t)b] = 1;
            // share of each copy's major end-members, kept as is and swapped
            double keep = 0., swap = 0.;
            for( long int i = 0; i < n; i++ )
            {
                const double xa = pa ? std::max( pm.X[ja+i], 0. ) / ta : 0., xb = pb ? std::max( pm.X[jb+i], 0. ) / tb : 0.;
                if( isMajor( ja+i ) ) { keep += xa; swap += xb; }
                if( isMajor( jb+i ) ) { keep += xb; swap += xa; }
            }
            const bool doSwap = swap > keep + 1e-9;
            native_trace_decide( "twinlabel a=%ld b=%ld keep=%.6g swap=%.6g swapped=%d", (long)a, (long)b, keep, swap, doSwap ? 1 : 0 );
            if( !doSwap )
                continue;
            // where the bounds of the two copies differ, each moved amount must fit the bounds of the copy it moves into
            bool fits = true;
            for( long int i = 0; i < n && fits; i++ )
                fits = ( pm.DLL[ja+i] == pm.DLL[jb+i] && pm.DUL[ja+i] == pm.DUL[jb+i] )
                       || ( pm.X[jb+i] >= pm.DLL[ja+i] && pm.X[jb+i] <= pm.DUL[ja+i]
                            && pm.X[ja+i] >= pm.DLL[jb+i] && pm.X[ja+i] <= pm.DUL[jb+i] );
            if( !fits )
                continue;
            for( long int i = 0; i < n; i++ )
            {
                const long int j1 = ja+i, j2 = jb+i;
                for( double* v : { pm.X, pm.Y, pm.XY, pm.lnGam, pm.lnGmo, pm.Gamma, pm.Wx, pm.F, pm.Fx, pm.F0, pm.Y_la, pm.Y_w } )
                    if( v ) std::swap( v[j1], v[j2] );
            }
            for( double* v : { pm.XF, pm.YF, pm.XFA, pm.YFA, pm.XFs, pm.Falps, pm.Falp, pm.FVOL, pm.FWGT } )
                if( v ) std::swap( v[a], v[b] );
            // the floor markers follow the amounts, so presence and the next warm start follow the same copy
            if( (size_t)b < phase_floor_parked.size() )
                std::swap( phase_floor_parked[(size_t)a], phase_floor_parked[(size_t)b] );
            if( (size_t)( jb+n ) <= zeroed_floor_amount.size() )
                for( long int i = 0; i < n; i++ )
                    std::swap( zeroed_floor_amount[(size_t)( ja+i )], zeroed_floor_amount[(size_t)( jb+i )] );
            nSwap++;
            ipm_logger->debug( "Two copies of one solid solution swapped their amounts to match their major end-members ({} and {})",
                               char_array_to_string( pm.SF[a]+MAXSYMB, MAXPHNAME ), char_array_to_string( pm.SF[b]+MAXSYMB, MAXPHNAME ) );
        }
    if( nSwap > 0 )
        RefreshFromAmounts();
    return nSwap;
}

/// Flags each phase that has a twin: another phase with the same end-members (same count and
/// same stoichiometry rows). Only such phases can show a miscibility gap; they are listed in the
/// trace and warned about if the floor never changed them.
std::vector<char> TMultiBase::PhaseHessianTwins() const
{
    std::vector<char> twin( (size_t)pm.FIs, 0 );
    const long int N = pm.N;
    std::vector<std::vector<std::vector<double>>> rows( (size_t)pm.FIs );
    long int p0 = 0;
    for( long int k = 0; k < pm.FIs; k++ )
    {
        const long int p1 = p0 + pm.L1[k];
        if( pm.PHC[k] != PH_AQUEL )
            for( long int j = p0; j < p1 && p1 <= pm.L; j++ )
            {
                std::vector<double> r( (size_t)N );
                for( long int i = 0; i < N; i++ ) r[(size_t)i] = pm.A[ i + j*N ];
                rows[(size_t)k].push_back( std::move(r) );
            }
        std::sort( rows[(size_t)k].begin(), rows[(size_t)k].end() );
        p0 = p1;
    }
    for( long int a = 0; a < pm.FIs; a++ )
        for( long int b = a+1; b < pm.FIs; b++ )
            if( rows[(size_t)a].size() > 1 && rows[(size_t)a] == rows[(size_t)b] )
                twin[(size_t)a] = twin[(size_t)b] = 1;
    return twin;
}

/// True for a species whose amount follows the redox level (H2, O2, ...) in a system where nothing sets that level.
/// The check of the bulk is done once, when it is first needed.
struct WarmRedox
{
    const TMultiBase& m;
#ifdef USE_OPTIMA_SOLVER
    bool done = false;
    TMultiBase::RedoxFreeCheck rf;
#endif
    explicit WarmRedox( const TMultiBase& mb ) : m( mb ) {}
    bool undetermined( long int j )
    {
#ifdef USE_OPTIMA_SOLVER
        if( !done ) { rf = m.CheckRedoxFree(); done = true; }
        const double e = m.RedoxShift( rf, j );
        return !std::isnan( e ) && fabs( e ) > 1e-6;
#else
        (void)j;
        return false;
#endif
    }
};


void TMultiBase::KeepColdAbsentIndexes( bool cold )
{
    if( (long int)coldAbsentIndex_.size() != pm.FIs )
        coldAbsentIndex_.assign( (size_t)pm.FIs, 0. );
    for( long int k = 0; k < pm.FIs; k++ )
        if( pm.XF[k] > pm.DSM )
            coldAbsentIndex_[(size_t)k] = 0.;
        else if( cold && pm.L1[k] > 1 )
            coldAbsentIndex_[(size_t)k] = pm.Falp[k];
    if( cold )
        coldAbsentB_ = ElementShares();
}

/// The element amounts as shares of their sum: the same for scaled and unscaled amounts (a solve works with scaled ones)
std::vector<double> TMultiBase::ElementShares() const
{
    std::vector<double> share( pm.B, pm.B + pm.N );
    double sum = 0.;
    for( double b : share ) sum += std::fabs( b );
    for( double& b : share ) b /= sum > 0. ? sum : 1.;
    return share;
}

/// True if each element share is within 1 % of that at the last cold start (a change below 1e-6 does not count)
bool TMultiBase::NearLastColdStart() const
{
    if( (long int)coldAbsentB_.size() != pm.N )
        return false;
    const std::vector<double> now = ElementShares();
    for( size_t i = 0; i < now.size(); i++ )
        if( std::fabs( now[i] - coldAbsentB_[i] ) > std::max( 0.01 * std::fabs( coldAbsentB_[i] ), 1e-6 ) )
            return false;
    return true;
}

extern thread_local bool g_inRescue;   // defined in node.cpp; a rescue step runs after a failed call

long int TMultiBase::WarmAbsentSolutionCheck( double absentBelow )
{
    if( base_param()->IpmWarmAbsent <= 0 || !pm.Falp || !pm.XF || !pm.L1 )
        return -1;
    // the rough index used by phase selection can call a non-ideal solution unstable when both end members are
    // absent; the exact index from the phase's own best composition decides here
    // a zero count means only that no index needed a new value; the scan below still reads them all
    s_absentBelow = absentBelow;
    ReportAbsentPhaseIndexes();
    s_absentBelow = -1.;
    long int kWorst = -1;
    // pa_IpmWarmAbsent 2: the index from the phase's own best composition is exact, so a small positive value already means the
    // phase lowers G (near a phase boundary the drive is small although the amount can be large)
    // Only after a change of temperature or pressure: then a phase boundary may have been crossed.
    extern thread_local bool g_tpChangedCall;
    double worst = ( base_param()->IpmWarmAbsent >= 2 && g_tpChangedCall ) ? std::min( base_param()->DF, 1e-5 ) : base_param()->DF;
    WarmRedox redox( *this );
    double total = 0.;
    for( long int k = 0; k < pm.FI; k++ ) total += std::max( pm.XF[k], 0. );
    bool traceFluid = false;
    // The same small limit for solids: a phase that should form can have a small index at the answer without it. Not in a rescue:
    // there, a cold start has often failed already, and the warm answer is the way out.
    const double oldLimit = worst;
    if( absentBelow < 0. && !g_inRescue )
        worst = std::min( worst, SolutionIndexLimit() );
    const double solidLimit = worst;
    double limitWorst = worst;   // the limit that the phase in kWorst has passed
    for( long int k = 0, p0 = 0; k < pm.FIs; p0 += pm.L1[k], k++ )
    {
        if( pm.L1[k] <= 1 )
            continue;
        const char ph = pm.PHC[k];
        // a non-ideal gas or fluid that is present only in a trace can stay there although it should grow
        // (an ideal gas in a trace is usually held there by an element that has no more to give)
        const bool fluid = absentBelow < 0. && ( ph == PH_GASMIX || ph == PH_PLASMA || ph == PH_FLUID )
                           && pm.sMod[k][SGM_MODE] != SM_IDEAL && pm.sMod[k][SPHAS_TYP] != SM_IDEAL;
        const bool trace = fluid && pm.XF[k] > pm.DSM && pm.XF[k] <= 1e-6 * total;
        // a small index can belong to a large amount of the phase
        const double own = fluid ? std::min( solidLimit, SolutionIndexLimit() ) : solidLimit;
        const double limit = kWorst < 0 ? own : std::max( own, worst );
        double index = pm.Falp[k];
        if( trace )
        {
            if( !( index > own ) )
                continue;
            std::vector<double> yb;
            try { index = -NativeTpdPhase( k, p0, yb ) / std::log( 10. ); } catch( ... ) { continue; }
            if( !( index > limit ) )
                continue;
        }
        else if( !( pm.XF[k] <= ( absentBelow < 0. ? pm.DSM : absentBelow ) && index > limit ) )
            continue;
        // A small index: if a cold start with nearly the same input left the phase out, another cold start does not help
        if( index <= oldLimit && (size_t)k < coldAbsentIndex_.size() && coldAbsentIndex_[(size_t)k] > 0.
            && index <= 2. * coldAbsentIndex_[(size_t)k] && NearLastColdStart() )
        {
            native_trace_decide( "coldabsentkept phase=%s index=%.4g cold=%.4g",
                                 trace_safe_name( char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) ).c_str(), index, coldAbsentIndex_[(size_t)k] );
            continue;
        }
        // a phase whose members are all held at their upper limits cannot form, whatever its index says
        bool canGrow = !pm.DUL;
        for( long int j = p0; j < p0 + pm.L1[k] && !canGrow; j++ )
            canGrow = pm.DUL[j] > pm.X[j] * ( 1. + 1e-9 );
        if( !canGrow )
            continue;
        // Where nothing sets the redox level, members such as H2 and O2 make the index meaningless. The phase then counts
        // only if the other members alone make it supersaturated.
        bool anyRedox = false;
        double sum = 0.;
        for( long int j = p0; j < p0 + pm.L1[k]; j++ )
        {
            if( redox.undetermined( j ) ) { anyRedox = true; continue; }
            double mu = -pm.G0[j] - ( pm.fDQF ? pm.fDQF[j] : 0. );
            for( long int i = 0; i < pm.N; i++ ) mu += pm.A[ i + j*pm.N ] * pm.U[i];
            sum += std::exp( std::min( mu, 700. ) );
        }
        if( anyRedox && !( sum > 0. && std::log10( sum ) > base_param()->DF ) )
        {
            native_trace_decide( "warmredoxskip phase=%s index=%.4g plain=%.4g",
                                 trace_safe_name( char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) ).c_str(), index,
                                 sum > 0. ? std::log10( sum ) : -999. );
            continue;
        }
        worst = index; kWorst = k; traceFluid = trace; limitWorst = limit;
    }
    if( kWorst < 0 )
        return -1;
    native_trace_decide( "warmabsentsolution phase=%s index=%.4g df=%.3g trace=%d",
                         trace_safe_name( char_array_to_string( pm.SF[kWorst] + MAXSYMB, MAXPHNAME ) ).c_str(), worst, limitWorst, traceFluid ? 1 : 0 );
    ipm_logger->debug( "Warm start: the {} phase {} is supersaturated (stability index {:.3g}); solved again from a cold start",
                       traceFluid ? "trace" : "absent", char_array_to_string( pm.SF[kWorst] + MAXSYMB, MAXPHNAME ), worst );
    return kWorst;
}

bool TMultiBase::WarmTwinSplitCheck()
{
    const double tol = base_param()->IpmTwinSplit;
    if( !( tol > 0. ) || !pm.X || pm.FIs < 2 )
        return false;
    const std::vector<char> twin = PhaseHessianTwins();
    if( twin.size() != (size_t)pm.FIs )
        return false;
    const long int N = pm.N;
    std::vector<long int> start( (size_t)pm.FIs + 1, 0 );
    for( long int k = 0; k < pm.FIs; k++ ) start[(size_t)k+1] = start[(size_t)k] + pm.L1[k];
    double sysTot = 0.;
    for( long int j = 0; j < pm.L; j++ ) sysTot += std::max( pm.X[j], 0. );
    const double presentMin = 1e-9 * sysTot;   // as WarnCollapsedTwins()
    auto sameColumn = [&]( long int i, long int j ) {
        for( long int r = 0; r < N; r++ )
            if( pm.A[ r + i*N ] != pm.A[ r + j*N ] ) return false;
        return true;
    };
    for( long int a = 0; a < pm.FIs; a++ )
        for( long int b = a+1; b < pm.FIs; b++ )
        {
            if( !twin[(size_t)a] || !twin[(size_t)b] || pm.L1[a] != pm.L1[b] || pm.L1[a] < 2 || start[(size_t)b+1] > pm.L )
                continue;
            double ta = 0., tb = 0.;
            for( long int j = start[(size_t)a]; j < start[(size_t)a+1]; j++ ) ta += std::max( pm.X[j], 0. );
            for( long int j = start[(size_t)b]; j < start[(size_t)b+1]; j++ ) tb += std::max( pm.X[j], 0. );
            if( !( ta > presentMin && tb > presentMin ) )
                continue;
            // the same end-members, in any order, and the same composition within 1e-3
            double dmax = 0.;
            bool matched = true;
            for( long int i = start[(size_t)a]; i < start[(size_t)a+1] && matched; i++ )
            {
                long int jm = -1;
                for( long int j = start[(size_t)b]; j < start[(size_t)b+1]; j++ )
                    if( sameColumn( i, j ) ) { jm = j; break; }
                if( jm < 0 ) { matched = false; break; }
                dmax = std::max( dmax, std::fabs( std::max( pm.X[i], 0. ) / ta - std::max( pm.X[jm], 0. ) / tb ) );
            }
            if( !matched || dmax > 1e-3 )
                continue;
            std::vector<double> ybest;
            // compared with the present composition: the small error left in a finished answer shifts both values
            double own = 0.;
            const double tpd = NativeTpdPhase( a, start[(size_t)a], ybest, &own );
            const double gain = own - tpd;
            const bool split = gain > tol;
            native_trace_decide( "twinsplit pair=%s|%s dfrac=%.3e tpd=%.3e own=%.3e gain=%.3e tol=%.1e cold=%d",
                                 char_array_to_string( pm.SF[a] + MAXSYMB, MAXPHNAME ).c_str(),
                                 char_array_to_string( pm.SF[b] + MAXSYMB, MAXPHNAME ).c_str(), dmax, tpd, own, gain, tol, split ? 1 : 0 );
            if( split )
            {
                ipm_logger->info( "Warm start: two copies of {} kept one composition where they should split "
                                  "(by {:.3g} RT per mole); solving again from a cold start",
                                  char_array_to_string( pm.SF[a] + MAXSYMB, MAXPHNAME ), gain );
                return true;
            }
        }
    return false;
}

namespace {
/// Search results kept within one GEM_run(): a phase evaluated alone (or ideal) repeats its result for the same inputs
struct TpdMemo { const void* model; long int k, n; double T, P; bool strong; long int basins; std::vector<double> c0;
                 double tpd; std::vector<double> y; bool threw; };
thread_local std::vector<TpdMemo> tpdMemo;
}

/// Forgets the kept search results; called at the start of each GEM_run()
void gems3k_clear_tpd_memo()
{
    tpdMemo.clear();
}

/// Depth of GEM_run() calls on this thread; a solver call outside GEM_run() forgets the kept search results
/// first, because the phase models can have changed since the last call.
thread_local long int g_gemRunDepth = 0;
void gems3k_clear_tpd_memo_outside_gem_run()
{
    if( g_gemRunDepth == 0 ) tpdMemo.clear();
}

double TMultiBase::NativeTpdPhase( long int k, long int p0, std::vector<double>& ybest, double* tpdOwn, bool quick )
{
    gems3k_timing::Scope timing( gems3k_timing::Tpd );
    g_tpdTrialThrew = false;
    if( tpdOwn ) *tpdOwn = 0.;
    const long int n = pm.L1[k], p1 = p0 + n, N = pm.N;
    ybest.assign( (size_t)n, 1.0 / std::max( 1L, n ) );
    if( n <= 1 || p1 > pm.L || !pm.X || !pm.U || !pm.A || !pm.lnGam )
        return 1e300;
    // The trial activity evaluations below also update the smoothing history; the solver's own is put back on exit.
    struct SmoothKeep { TMultiBase* m; std::vector<double> d; long int it; std::vector<long int> f;
        ~SmoothKeep() { m->smoothPrevD_ = d; m->smoothPrevIT_ = it; m->smoothFlips_ = f; } } smoothKeep{ this, smoothPrevD_, smoothPrevIT_, smoothFlips_ };
    struct Save { double* p; std::vector<double> v; };
    std::vector<Save> saved;
    auto keep = [&saved]( double* p, long int m ) { if( p && m > 0 ) saved.push_back( { p, std::vector<double>( p, p + m ) } ); };
    keep( pm.X, pm.L );      keep( pm.XF, pm.FI );     keep( pm.XFA, pm.FIs );
    keep( pm.G, pm.L );      keep( pm.lnGam, pm.L );   keep( pm.lnGmo, pm.L );
    keep( pm.Gamma, pm.L );  keep( pm.F0, pm.L );      keep( pm.fDQF, pm.L );
    keep( pm.Wx, pm.L );     keep( pm.FitVar, 5 );
    auto restoreBase = [&saved]() { for( const Save& c : saved ) std::copy( c.v.begin(), c.v.end(), c.p ); };

    std::vector<double> c0( (size_t)n );
    for( long int j = p0; j < p1; j++ )
    {
        double au = 0.;
        for( long int i = 0; i < N; i++ ) au += pm.A[ i + j*N ] * pm.U[i];
        c0[(size_t)(j-p0)] = au - ( pm.G0[j] + pm.fDQF[j] );
    }
    double tpdMin = 1e300;
    const char smod = pm.sMod[k][SPHAS_TYP];
    const bool alone = PhaseModelAlone( k );
    // An ideal mixture has no activity terms, so a trial composition needs no model call at all.
    const bool ideal = !alone && pm.sMod[k][SGM_MODE] == SM_IDEAL;
    // A phase evaluated alone (or ideal) gives the same search result for the same prices, temperature, pressure,
    // model and search settings: a repeated search takes the kept result.
    const bool memoOk = alone || ideal;
    const void* modelId = phSolMod ? (const void*)phSolMod[k] : nullptr;
    const long int basinsNow = base_param()->TpdStrongBasins;
    if( memoOk && !tpdOwn )
        for( const TpdMemo& e : tpdMemo )
            if( e.model == modelId && e.k == k && e.n == n && e.T == pm.Tc && e.P == pm.Pc && e.strong == g_tpdStrongSearch
                && e.basins == basinsNow && e.c0 == c0 )
            {
                ybest = e.y;
                g_tpdTrialThrew = e.threw;
                return e.tpd;
            }
    std::vector<double> lw( (size_t)n );
    // A phase evaluated alone, or an ideal one, writes only its own slices of Wx and lnGam, and each trial writes all
    // of them: the full state is put back once at the end. The other trials change more and start from the base state.
    auto evalY = [&]( const std::vector<double>& y, std::vector<double>& ynew ) -> double {
        if( !alone && !ideal )
            restoreBase();
        if( ideal )
            for( long int a = 0; a < n; a++ ) pm.lnGam[p0+a] = 0.;
        else if( alone )
        {
            double sy = 0.;
            for( long int a = 0; a < n; a++ ) sy += std::max( y[(size_t)a], 1e-300 );
            for( long int a = 0; a < n; a++ ) { pm.Wx[p0+a] = std::max( y[(size_t)a], 1e-300 ) / sy; pm.lnGam[p0+a] = 0.; }
            SolModActCoeff( k, smod );
        }
        else
        {
            for( long int j = p0; j < p1; j++ ) pm.X[j] = std::max( y[(size_t)(j-p0)], 1e-300 );
            TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
            CalculateActivityCoefficients( LINK_UX_MODE );
        }
        double mx = -1e300;
        for( long int a = 0; a < n; a++ ) { lw[(size_t)a] = c0[(size_t)a] - pm.lnGam[p0+a]; mx = std::max( mx, lw[(size_t)a] ); }
        double s = 0.;
        ynew.resize( (size_t)n );
        for( long int a = 0; a < n; a++ ) { ynew[(size_t)a] = exp( lw[(size_t)a] - mx ); s += ynew[(size_t)a]; }
        for( long int a = 0; a < n; a++ ) ynew[(size_t)a] /= s;
        double tpd = 0.;
        for( long int a = 0; a < n; a++ )
            if( y[(size_t)a] > 0. ) tpd += y[(size_t)a] * ( log( y[(size_t)a] ) - lw[(size_t)a] );
        if( tpd < tpdMin ) { tpdMin = tpd; ybest = y; }
        return tpd;
    };
    try
    {
        if( tpdOwn )
        {
            // the value at the present composition, for the caller only: the search below does not use it
            std::vector<double> own( (size_t)n ), next;
            double t = 0.;
            for( long int a = 0; a < n; a++ ) { own[(size_t)a] = std::max( pm.X[p0+a], 0. ); t += own[(size_t)a]; }
            if( t > 0. )
            {
                const std::vector<double> y0 = ybest;
                for( double& x : own ) x /= t;
                *tpdOwn = evalY( own, next );
                tpdMin = 1e300; ybest = y0;
            }
        }
        std::vector<std::vector<double>> starts;
        for( long int a = 0; a < n; a++ )
        {
            std::vector<double> v( (size_t)n, 1e-6 / std::max( 1L, n - 1 ) );
            v[(size_t)a] = 1. - 1e-6;
            starts.push_back( v );
        }
        {
            const double mx = *std::max_element( c0.begin(), c0.end() );
            double s = 0.;
            std::vector<double> v( (size_t)n );
            for( long int a = 0; a < n; a++ ) { v[(size_t)a] = exp( c0[(size_t)a] - mx ); s += v[(size_t)a]; }
            for( double& x : v ) x /= s;
            starts.push_back( v );
        }
        starts.push_back( std::vector<double>( (size_t)n, 1.0 / n ) );
        if( g_tpdStrongSearch && n >= 3 && n <= 4 )
        {
            // A full composition grid as starts (5 % steps for 3 members, 10 % for 4), for a certificate.
            const int m = ( n == 3 ) ? 20 : 10;
            std::vector<int> c( (size_t)n, 0 );
            std::function<void(long int,int)> rec = [&]( long int a, int left ) {
                if( a == n - 1 ) { c[(size_t)a] = left; std::vector<double> v( (size_t)n );
                    for( long int q = 0; q < n; q++ ) v[(size_t)q] = std::max( (double)c[(size_t)q] / m, 1e-6 );
                    double t = 0.; for( double x : v ) t += x; for( double& x : v ) x /= t; starts.push_back( v ); return; }
                for( int q = 0; q <= left; q++ ) { c[(size_t)a] = q; rec( a + 1, left - q ); } };
            rec( 0, m );
        }
        if( n == 2 )
            for( int g = 1; g < 20; g++ ) starts.push_back( { g / 20., 1. - g / 20. } );
        if( g_tpdStrongSearch && n == 2 )
        {
            // 1 % steps, and points close to either end, for a certificate.
            for( int g = 1; g < 100; g++ ) starts.push_back( { g / 100., 1. - g / 100. } );
            for( double e : { 1e-4, 3e-4, 1e-3, 3e-3, 0.02, 0.05 } ) { starts.push_back( { e, 1. - e } ); starts.push_back( { 1. - e, e } ); }
        }
        else
            for( long int a = 0; a < n && starts.size() < 64; a++ )
                for( long int b2 = a + 1; b2 < n && starts.size() < 64; b2++ )
                {
                    std::vector<double> v( (size_t)n, 1e-6 ); v[(size_t)a] = 0.5; v[(size_t)b2] = 0.5;
                    double t = 0.; for( double x : v ) t += x; for( double& x : v ) x /= t;
                    starts.push_back( v );
                }
        std::vector<double> tmp;
        std::vector<double> yf;
        auto follow = [&]( const std::vector<double>& y0, double tol, int maxit ) {
            yf = y0;
            std::vector<double>& y = yf;
            for( int it = 0; it < maxit; it++ )
            {
                evalY( y, tmp );
                double d = 0.;
                for( long int a = 0; a < n; a++ ) d = std::max( d, fabs( tmp[(size_t)a] - y[(size_t)a] ) );
                y = tmp;
                if( d < tol ) break;
            }
        };
        double xbGrid = -1., tbGrid = 1e300;   // best 1 % point of a two-member phase, from the screen
        // pa_TpdStrongBasins: on the thorough search, try every start once and follow only the corner, ideal and
        // uniform starts and the best few starts that lie apart from each other.
        const long int basins = base_param()->TpdStrongBasins;
        if( g_tpdStrongSearch && basins > 0 )
        {
            const size_t nBase = (size_t)n + 2;
            std::vector<double> t0( starts.size() );
            for( size_t q = 0; q < starts.size(); q++ )
            {
                t0[q] = evalY( starts[q], tmp );
                if( n == 2 )
                {
                    const double g = starts[q][0] * 100., gr = std::round( g );
                    if( gr >= 1. && gr <= 99. && fabs( g - gr ) < 1e-9 && t0[q] < tbGrid ) { tbGrid = t0[q]; xbGrid = gr / 100.; }
                }
            }
            std::vector<size_t> ord;
            for( size_t q = nBase; q < starts.size(); q++ ) ord.push_back( q );
            std::sort( ord.begin(), ord.end(), [&t0]( size_t a, size_t b ) { return t0[a] < t0[b]; } );
            std::vector<size_t> chosen;
            for( size_t q : ord )
            {
                if( (long int)chosen.size() >= basins ) break;
                bool isClose = false;
                for( size_t c : chosen )
                {
                    double d = 0.;
                    for( long int a = 0; a < n; a++ ) d = std::max( d, fabs( starts[q][(size_t)a] - starts[c][(size_t)a] ) );
                    if( d < 0.15 ) { isClose = true; break; }
                }
                if( !isClose ) chosen.push_back( q );
            }
            // A two-member phase gets its interior from the scan below; the others follow the chosen starts.
            for( size_t q = 0; q < nBase && q < starts.size(); q++ ) follow( starts[q], 1e-8, 60 );
            if( n != 2 )
                for( size_t q : chosen ) follow( starts[q], 1e-8, 60 );
        }
        else
        {
            // The quick search stops earlier on each start. A phase with two members keeps the full search: it is cheap.
            const bool early = quick && n > 2;
            for( const auto& y : starts )
                follow( y, early ? 1e-7 : 1e-11, early ? 60 : 300 );
        }
        if( n == 2 )
        {
            // A strongly non-ideal phase can have a narrow dip that lies between the starts and that the
            // steps above do not reach: scan in 1 % steps, then narrow the best interval.
            double xb = 0.5, tb = 1e300;
            if( xbGrid > 0. ) { xb = xbGrid; tb = tbGrid; }   // the screen already tried the 1 % points
            else
            for( int g = 1; g < 100; g++ )
            {
                const double t = evalY( { g / 100., 1. - g / 100. }, tmp );
                if( t < tb ) { tb = t; xb = g / 100.; }
            }
            double lo = std::max( xb - 0.01, 1e-9 ), hi = std::min( xb + 0.01, 1. - 1e-9 );
            const double r = 0.5 * ( sqrt( 5. ) - 1. );
            double x1 = hi - r * ( hi - lo ), x2 = lo + r * ( hi - lo );
            double t1 = evalY( { x1, 1. - x1 }, tmp ), t2 = evalY( { x2, 1. - x2 }, tmp );
            for( int it = 0; it < 30; it++ )
            {
                if( t1 < t2 ) { hi = x2; x2 = x1; t2 = t1; x1 = hi - r * ( hi - lo ); t1 = evalY( { x1, 1. - x1 }, tmp ); }
                else          { lo = x1; x1 = x2; t1 = t2; x2 = lo + r * ( hi - lo ); t2 = evalY( { x2, 1. - x2 }, tmp ); }
            }
        }
    }
    catch( ... ) { tpdMin = 1e300; g_tpdTrialThrew = true; }
    try
    {
        restoreBase();
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
        CalculateActivityCoefficients( LINK_UX_MODE );   // re-seed the TSolMod objects at the base state
    }
    catch( ... ) {}
    restoreBase();
    if( memoOk && !quick )   // a quick result does not replace a full one
    {
        if( tpdMemo.size() >= 512 ) tpdMemo.clear();
        tpdMemo.push_back( { modelId, k, n, pm.Tc, pm.Pc, g_tpdStrongSearch, basinsNow, c0, tpdMin, ybest, g_tpdTrialThrew } );
    }
    return tpdMin;
}

bool TMultiBase::PresentPhaseUnstable( long int& k, double& drive )
{
    k = -1; drive = 0.;
    double tpdMin = -base_param()->DF * std::log( 10. );   // the same drive as the absent-phase test (log10 index pa_DF)
    for( long int q = 0, jb = 0; q < pm.FIs; jb += pm.L1[q], q++ )
    {
        const char ph = pm.PHC[q];
        if( pm.L1[q] < 2 || !( pm.XF[q] > pm.DSM ) || ph == PH_AQUEL || ph == PH_GASMIX || ph == PH_PLASMA || ph == PH_FLUID
            || ph == PH_SORPTION || ph == PH_POLYEL || ph == PH_ADSORPT || ph == PH_IONEX || pm.sMod[q][SPHAS_TYP] == SM_IDEAL )
            continue;
        // the search also tries compositions with members that are switched off, so such a phase gives no warning
        bool off = false;
        for( long int j = jb; j < jb + pm.L1[q] && pm.DUL; j++ ) off = off || !( pm.DUL[j] > 0. );
        if( off )
            continue;
        std::vector<double> yb;
        double tpd = 0.;
        // The quick search follows the same starts as the full one. The result gives a warning and, in the Optima modes, can start a second solve.
        try { tpd = NativeTpdPhase( q, jb, yb, nullptr, true ); } catch( ... ) { continue; }
        if( tpd < tpdMin ) { tpdMin = tpd; k = q; }
    }
    if( k < 0 ) return false;
    drive = tpdMin;
    return true;
}

void native_trace_run_result( const MULTI& pm, long int mode, long int status, TMultiBase* mb )
{
    FILE* ntf = native_trace_file();
    if( !ntf || native_trace_quiet_depth > 0 )
        return;

    // The requested mode, captured by the caller before the dispatch.
    const char* mname;
    switch( mode )
    {
      case 1:  mname = "AIA";  break;
      case 5:  mname = "SIA";  break;
      case 10: mname = "AOP";  break;
      case 14: mname = "SOP";  break;
      case 18: mname = "ROP";  break;
      case 22: mname = "HOP";  break;
      case 26: mname = "SHP";  break;
      default: mname = "?";    break;
    }

    // Cost of the call: instructions (-1 = not allowed here) and the work counts, before any trace work below.
    {
        const long long v = trace_instructions();
        const SolverWork& w = g_solverWork;
        fprintf( ntf, "COST  mode=%s status=%ld instr=%lld gx=%ld act=%ld qr=%ld ne=%ld bal=%ld mbr=%ld\n",
                 mname, (long)status, v >= 0 && s_costInstr >= 0 ? v - s_costInstr : -1LL,
                 w.gx - s_costStart.gx, w.act - s_costStart.act, w.qr - s_costStart.qr,
                 w.ne - s_costStart.ne, w.bal - s_costStart.bal, w.mbr - s_costStart.mbr );
    }

    // FNV-1a over the present-phase names, order-independent by XOR-folding each phase's hash:
    // the assemblage is a set.
    unsigned long long akey = 0ull;
    long int nPresent = 0;

    // Phase names - full, and unique within the system (names=2). pm.SF[k] is MAXSYMB characters
    // of phase-class code and padding, then the MAXPHNAME-character name: the internal run of
    // blanks becomes one underscore and the trailing padding is trimmed, so each phase is one
    // token. A repeated name carries its occurrence number, "~2", "~3", counted over all FI
    // phases in system order, so a phase keeps the same label whichever phases are present.
    std::vector<std::string> keyName( (size_t)pm.FI );
    {
        std::map<std::string, long int> seen;
        for( long int k = 0; k < pm.FI; k++ )
        {
            std::string pn = char_array_to_string( pm.SF[k], MAXSYMB + MAXPHNAME );
            while( !pn.empty() && pn.back() == ' ' ) pn.pop_back();
            std::string t; bool sp = false;
            for( char c : pn )
            {
                if( c == ' ' || c == '\t' ) { sp = true; continue; }
                if( sp && !t.empty() ) t += '_';
                sp = false;
                // ',' ':' '=' are this line's own separators; some phase names contain a comma.
                t += ( c == ',' || c == ':' || c == '=' ) ? '/' : c;
            }
            const long int occ = ++seen[t];
            keyName[(size_t)k] = occ > 1 ? t + "~" + std::to_string( occ ) : t;
        }
    }

    fprintf( ntf, "KEY   mode=%s status=%ld pH=%.6f pe=%.6f IS=%.6e phases=",
             mname, (long)status, pm.pH, pm.pe, pm.IC );
    for( long int k = 0; k < pm.FI; k++ )
    {
        if( pm.XF[k] <= pm.DSM )
            continue;
        const std::string& pn = keyName[(size_t)k];
        unsigned long long h = 1469598103934665603ull;
        for( char c : pn ) { h ^= (unsigned char)c; h *= 1099511628211ull; }
        akey ^= h;
        // amount and molar volume: the second is the raw material for the fluid-root
        // axis this deliberately does not classify (see above). FVOL is cm3.
        const double vmol = ( pm.XF[k] > 0. && pm.FVOL != nullptr ? pm.FVOL[k] / pm.XF[k] : 0. );
        fprintf( ntf, "%s%s:%.6e:%.6e", ( nPresent ? "," : "" ), pn.c_str(), pm.XF[k], vmol );
        nPresent++;
    }
    fprintf( ntf, " nph=%ld akey=%016llx names=2%s\n", (long)nPresent, akey, g_aqueousAbsent ? " aq=absent" : "" );

    // CERT record - the answer certificate, computed on the returned amounts pm.X for every mode:
    //   mb_rel  worst |C_i| / (B_i * DHBM) over the ordinary ICs [0, N-E); > 1 fails the relative
    //           test MBR applies (an IC with B_i = 0 and a non-zero residual reads 1e300)
    //   mb_abs  worst |C_i| over the same range
    //   chg_abs worst |C_i| over the charge row(s) [N-E, N)
    //   mb_pass mb_rel <= 1 (pa_DT's absolute floor is not applied)
    // Report-only fields, not part of mb_pass:
    //   kkt_max        worst sign-aware reduced-gradient residual over the present species, in
    //                  RT, at the dual pm.U[] (compare with pa_GAS; read dual_dirs first).
    //   curv_min       smallest eigenvalue of any present multicomponent non-aqueous phase's
    //                  symmetrised FD curvature block; < 0 = converged inside a spinodal;
    //                  1e300 = no phase qualified.
    //   dual_dirs      free dual directions = N - rank of the interior species' stoichiometry;
    //                  > 0 means the dual is not determined by the answer, so kkt_max on the
    //                  bound-active species depends on where the solver stopped.
    //                  dual_rank/dual_of carry the rank and N.
    //   dual_resolved  -1 no free-dual search ran, 0 searched and failed, 1 searched and resolved
    //                  (only the Optima path searches).
    // Total G and pm.Falp are not recorded: they are refreshed by the native path only. Runs
    // only when the trace file is open.
    double certKkt = -1., certCurv = 1e300;
    long int certKktJ = -1, certCurvK = -1, certRank = 0, certNic = pm.N, certDirs = -1;
    // stab_ss / stab_ph / stab_n / stab_dis - pa_StabTPD: min TPD in RT over the absent
    // multicomponent phases scanned (1e300 = none scanned or pa_StabTPD = 0), the phase carrying
    // it, how many were scanned, and how many the single-point index misclassifies.
    double certStab = 1e300;
    long int certStabK = -1, certStabN = 0, certStabDis = 0;
    // dual_zz - how far the charge direction lies outside the interior species' span (-1 = no charge).
    double certZz = -1.;
    if( mb )
    {
        std::vector<double> certF;
        mb->CertPrimalPotentials( certF );
        certKkt  = mb->CertKktMax( certF, certKktJ );
        certDirs = mb->CertDualFreeDirs( certF, certRank, certNic, &certZz );
        certCurv = mb->CertCurvMin( certCurvK );
        certStab = mb->CertStabTPD( certStabK, certStabN, certStabDis );
    }
    // Separator-safe, as the KEY record's names: ' ', ',', ':' and '=' are this line's separators.
    auto certSafeName = []( const char* raw, size_t len ) {
        std::string s0 = char_array_to_string( raw, (int)len );
        while( !s0.empty() && ( s0.back() == ' ' || s0.back() == '\0' ) ) s0.pop_back();
        std::string t; bool sp = false;
        for( char c : s0 )
        {
            if( c == ' ' || c == '\t' ) { sp = true; continue; }
            if( sp && !t.empty() ) t += '_';
            sp = false;
            t += ( c == ',' || c == ':' || c == '=' ) ? '/' : c;
        }
        return t.empty() ? std::string( "-" ) : t;
    };
    const std::string certKktName  = certKktJ  >= 0 ? certSafeName( pm.SM[certKktJ], MAXDCNAME )
                                                    : std::string( "-" );
    // The phase of the kkt_species: several phases can share end-member names.
    std::string certKktPhase = "-";
    if( certKktJ >= 0 )
        for( long int k = 0, j0 = 0; k < pm.FI; j0 += pm.L1[k], k++ )
            if( certKktJ < j0 + pm.L1[k] ) { certKktPhase = certSafeName( pm.SF[k], MAXSYMB + MAXPHNAME ); break; }
    const std::string certCurvName = certCurvK >= 0 ? certSafeName( pm.SF[certCurvK], MAXSYMB + MAXPHNAME )
                                                    : std::string( "-" );
    const std::string certStabName = certStabK >= 0 ? certSafeName( pm.SF[certStabK], MAXSYMB + MAXPHNAME )
                                                    : std::string( "-" );

    if( pm.X && pm.B && pm.A && pm.N > 0 )
    {
        const long int Z = pm.N - pm.E;
        long int iRel = -1, iAbs = -1, iChg = -1, iSeed = -1;
        double rel = 0., absr = 0., chg = 0., relSeed = 0., hRel = 0.;
        // pa_IpmBalanceStep = 2 on a redox-free bulk: the H balance follows from the O and charge balances; its
        // residual is reported as h_rel and is not part of mb_pass.
        const long int hDropC = mb ? mb->RedoxFreeDropRow() : -1;
        for( long int i = 0; i < pm.N; i++ )
        {
            double c = pm.B[i];
            for( long int j = 0; j < pm.L; j++ )
                c -= pm.A[i + j*pm.N] * pm.X[j];
            const double a = fabs( c );
            if( i >= Z )
            {
                if( a > chg ) { chg = a; iChg = i; }
                continue;
            }
            if( a > absr ) { absr = a; iAbs = i; }
            const double bar = pm.B[i] * pm.DHBM;
            const double r = bar > 0. ? a / bar : ( a > 0. ? 1e300 : 0. );
            if( i == hDropC ) { hRel = r; continue; }
            // A default seed (ICIsDefaultSeed()) is reported apart as mb_seed_rel and does not
            // enter mb_pass.
            if( mb && mb->ICIsDefaultSeed( i ) )
            {
                if( r > relSeed ) { relSeed = r; iSeed = i; }
                continue;
            }
            if( r > rel ) { rel = r; iRel = i; }
        }
        auto icName = [&pm]( long int i ) {
            if( i < 0 ) return std::string( "-" );
            std::string s = char_array_to_string( pm.SB[i], MAXICNAME );
            while( !s.empty() && ( s.back() == ' ' || s.back() == '\0' ) ) s.pop_back();
            return s.empty() ? std::string( "-" ) : s;
        };
        // mb_rel_b: the bulk amount of the IC carrying mb_rel. mb_seed_rel / mb_seed_ic: worst
        // relative residual over the default seeds, which mb_pass leaves out (0 and "-" when
        // nothing is marked of interest). New fields are appended at the end of the line, so
        // existing readers are unaffected.
        fprintf( ntf, "CERT  mode=%s status=%ld mb_rel=%.3e mb_rel_ic=%s mb_rel_b=%.3e mb_abs=%.3e"
                      " mb_abs_ic=%s chg_abs=%.3e chg_ic=%s mb_pass=%d mb_seed_rel=%.3e mb_seed_ic=%s"
                      " kkt_max=%.3e kkt_species=%s curv_min=%.6e curv_phase=%s"
                      " dual_dirs=%ld dual_rank=%ld dual_of=%ld dual_resolved=%d"
                      " stab_ss=%.6e stab_ph=%s stab_n=%ld stab_dis=%ld kkt_phase=%s dual_zz=%.3e hdrop=%d h_rel=%.3e\n",
                 mname, (long)status, rel, icName( iRel ).c_str(), iRel >= 0 ? pm.B[iRel] : 0.,
                 absr, icName( iAbs ).c_str(), chg, icName( iChg ).c_str(), rel <= 1. ? 1 : 0,
                 relSeed, icName( iSeed ).c_str(),
                 certKkt, certKktName.c_str(), certCurv, certCurvName.c_str(),
                 (long)certDirs, (long)certRank, (long)certNic, native_cert_dualfree_get(),
                 certStab, certStabName.c_str(), (long)certStabN, (long)certStabDis, certKktPhase.c_str(), certZz,
                 hDropC >= 0 ? 1 : 0, hRel );
    }

    // RANK record: the geometry and conditioning of the present species' stoichiometry at the
    // returned answer, for every mode.
    //   rank/of/pres   numerical rank of the present species' stoichiometry (row-scaled) against
    //                  pm.N, and how many species were present.
    //   sv_ratio(_raw) sigma_min/sigma_max of the present columns, row-scaled and unscaled.
    //   chg_res/span   whether the charge row, over present columns, is implied by the element
    //                  rows at this answer (chg_span=1: it carries no independent information).
    //   cond_ipm(_jac) condition number of A_p diag(w) A_p^T for IPM's weight, plain and after
    //   cond_mbr(_jac) symmetric Jacobi scaling; likewise for MBR's weight.
    // Report-only; computed only when the trace file is open.
    if( mb && pm.X && pm.A && pm.N > 0 )
    {
        TMultiBase::CertRankReport rk;
        mb->CertRank( rk );
        fprintf( ntf, "RANK  mode=%s status=%ld rank=%ld of=%ld pres=%ld sv_ratio=%.3e"
                      " sv_ratio_raw=%.3e chg_res=%.3e chg_span=%d cond_ipm=%.3e cond_ipm_jac=%.3e"
                      " cond_mbr=%.3e cond_mbr_jac=%.3e\n",
                 mname, (long)status, (long)rk.rank, (long)rk.of, (long)rk.pres,
                 rk.sv_ratio, rk.sv_ratio_raw, rk.chg_res, rk.chg_span,
                 rk.cond_ipm, rk.cond_ipm_jac, rk.cond_mbr, rk.cond_mbr_jac );
    }
    fflush( ntf );
}

/// Worst relative and worst absolute mass-balance residual of the amount vector `amt`, recomputed
/// locally (pm.C[] is MBR's scratch and one update stale), over the ordinary IC range [0, Z) -
/// the charge row is excluded, as in MBR's convergence loops - each with the IC that carries it.
/// `rel` is normalised so that rel > 1 means "fails the relative test MBR applies".
static void native_trace_mb_of( const MULTI& pm, const double* amt,
                                long int& iRelOut, double& relOut,
                                long int& iAbsOut, double& absOut )
{
    const long int Z = pm.N - pm.E;
    iRelOut = iAbsOut = -1; relOut = absOut = 0.;
    for( long int i = 0; i < Z; i++ )
    {
        double c = pm.B[i];
        for( long int j = 0; j < pm.L; j++ )
            c -= pm.A[i + j*pm.N] * amt[j];
        const double a = fabs( c );
        if( a > absOut ) { absOut = a; iAbsOut = i; }
        const double bar = pm.B[i] * pm.DHBM;
        const double r = bar > 0. ? a / bar : ( a > 0. ? 1e300 : 0. );
        if( r > relOut ) { relOut = r; iRelOut = i; }
    }
}
/// True if some element fails its balance test. With an absolute cutoff, an element fails only if it is
/// outside both its relative tolerance and the cutoff; both tests apply to the same element.
/// With pa_MbClassRule > 0 (classRule), the test of the refinement is used instead: a trace element (below classRule
/// times the largest element) keeps the relative test, a major one only the absolute cutoff of the class rule.
static bool mb_some_ic_fails( const MULTI& pm, const double* amt, bool useAbs, double absCut, double classRule = 0., double dt = 0. )
{
    const long int Z = pm.N - pm.E;
    double traceB = 0., absCls = 0.;
    if( classRule > 0. )
    {
        for( long int i = 0; i < Z; i++ ) traceB = std::max( traceB, pm.B[i] );
        traceB *= classRule;
        const double e = fabs( dt );
        absCls = ( e >= 2. ) ? pow( 10., -e ) : pm.DHBM * 1e5;
    }
    for( long int i = 0; i < Z; i++ )
    {
        double c = pm.B[i];
        for( long int j = 0; j < pm.L; j++ )
            c -= pm.A[i + j*pm.N] * amt[j];
        const double a = fabs( c );
        const double bar = pm.B[i] * pm.DHBM;
        const bool relOut = bar > 0. ? a > bar : a > 0.;
        if( classRule > 0. )
        {
            if( pm.B[i] < traceB ? relOut : a > absCls )
                return true;
            continue;
        }
        if( relOut && ( !useAbs || a > absCut ) )
            return true;
    }
    return false;
}
static void native_trace_mb( const MULTI& pm, long int& iRelOut, double& relOut,
                                              long int& iAbsOut, double& absOut )
{
    native_trace_mb_of( pm, pm.Y, iRelOut, relOut, iAbsOut, absOut );
}

double TMultiBase::MassBalanceRel( const double* amt ) const
{
    long int iRel, iAbs;
    double rel, absr;
    native_trace_mb_of( pm, amt, iRel, rel, iAbs, absr );
    return rel;
}

/// One STAGE line for MBR/IPM entry and exit. `what` is "enter" or "exit";
/// eRet < 0 omits the return-code field. The residual pair is only meaningful
/// once a primal exists, hence `withResidual`.
///
/// `binding` names which of MBR's two tests would reject this state, using the
/// project's own pa_DT exactly as the convergence branches do: with DT == 0
/// only the relative test exists; with DT != 0 an IC must exceed BOTH (the
/// absolute cutoff is a floor under the relative bar - see the long comment at
/// that branch). "ok" means the state passes, i.e. MBR would call it converged.
static void native_trace_stage( const MULTI& pm, const BASE_PARAM* pa_p,
                                const char* stage, const char* what,
                                long int eRet, bool withResidual )
{
    FILE* fp = native_trace_file();
    if( !fp ) return;
    long int nz = 0;
    for( long int j = 0; j < pm.L; j++ )
        if( pm.Y[j] == 0. ) nz++;
    fprintf( fp, "STAGE %-3s %-5s K2=%ld ITF=%ld ITG=%ld IT=%ld zeroDC=%ld",
             stage, what, (long)pm.K2, (long)pm.ITF, (long)pm.ITG, (long)pm.IT, (long)nz );
    if( eRet >= 0 )
        fprintf( fp, " eRet=%ld", (long)eRet );
    if( withResidual )
    {
        long int ir, ia; double r, a;
        native_trace_mb( pm, ir, r, ia, a );
        const double e = fabs( (double)pa_p->DT );
        const double absCut = ( e < 2. ) ? pm.DHBM : pow( 10., -e );
        const bool relFail = ( r > 1. );
        const bool absFail = ( a > absCut );
        const char* binding = !pa_p->DT ? ( relFail ? "rel" : "ok" )
                                        : ( ( relFail && absFail ) ? "rel+abs" : "ok" );
        fprintf( fp, " worstRelIC=%s rel=%.6e worstAbsIC=%s abs=%.6e absCut=%.3e DT=%d binding=%s",
                 ir >= 0 ? char_array_to_string( pm.SB[ir], MAXICNAME ).c_str() : "-", r,
                 ia >= 0 ? char_array_to_string( pm.SB[ia], MAXICNAME ).c_str() : "-", a,
                 absCut, (int)pa_p->DT, binding );
    }
    fprintf( fp, "\n" );
    fflush( fp );
}

/// One MBRX line naming the exit path MassBalanceRefinement() took. The return code does not
/// distinguish "every IC passed" from "gave up, and the strict check did not apply": the
/// post-loop guard
///
///     if( pa_p->DW && ( WhereCalledFrom == 0L || pm.pNP ) )
///
/// is false for a cold call's second MBR (WhereCalledFrom = pm.K2 >= 1, pm.pNP = 0), which then
/// returns iRet = 0 on a state its own per-IC test rejects.
static void native_trace_mbr_exit( const MULTI& pm, const BASE_PARAM* pa_p,
                                   const char* reason, long int whereFrom,
                                   long int it1, long int iRet, bool restored )
{
    FILE* fp = native_trace_file();
    if( !fp ) return;
    const bool strictApplies = ( pa_p->DW && ( whereFrom == 0L || pm.pNP ) );
    fprintf( fp, "MBRX  reason=%s from=%ld IT1=%ld DP=%d iRet=%ld restoredBest=%d"
                 " DW=%d pNP=%ld strictCheckApplies=%d\n",
             reason, (long)whereFrom, (long)it1, (int)pa_p->DP, (long)iRet,
             (int)restored, (int)pa_p->DW, (long)pm.pNP, (int)strictApplies );
    fflush( fp );
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Call to GEM IPM calculation of equilibrium state in MULTI
/// (with already scaled GEM problem)
// pa_MbReproject: repairs an unsatisfied mass balance on the answer by projecting Y back onto
// A.Y = b with one solve over a set of N species. The set is rank-revealing: species in
// decreasing amount, each kept only if its column raises the rank (the most abundant species
// alone can be exactly linearly dependent, e.g. H2O = H+ + OH-). All N rows take part, the
// charge row included, so the correction cannot introduce a charge imbalance.
bool TMultiBase::MassBalanceReproject( double* amt, bool keepPartial, bool refresh )
{
    const long int N = pm.N, L = pm.L;
    if( N < 1 || L < N || !pm.A || !pm.B || !amt ) return false;
    // The last selection of carrier species: the formula columns it looked at, in order, and the ones it took.
    // The selection depends only on these columns, so it is used again when the next one would look at the same.
    struct Selection { long int N = 0; std::vector<long int> seen, taken; std::vector<double> cols; };
    static thread_local Selection sel;

    long int i1 = -1, i2 = -1; double relOld = 0., absOld = 0.;
    native_trace_mb_of( pm, amt, i1, relOld, i2, absOld );
    if( !( relOld > 0. ) ) return false;

    // The state on entry, for a full revert if the whole attempt fails to improve.
    std::vector<double> Xorig( amt, amt + L );

    // Iterated projection: when a component has to be clamped (at 0 or at its own limit), the next
    // pass sorts it last, so the rank-revealing selection picks a different carrier for that direction. Each pass must
    // strictly improve the worst relative residual or it is undone and the loop stops.
    // Bounded: the extra passes are kept only if they bring the answer under its own tolerance;
    // otherwise the single-pass result is kept, since a partial repair still moves the answer.
    // With keepPartial the multi-pass result is kept anyway (used where amt only seeds the next
    // solver iterations and is not the returned answer).
    const long int maxPass = 8;
    long int nClamped = 0, nPass = 0;
    double relCur = relOld, absCur = absOld;
    bool improved = false;
    std::vector<double> Xsingle; double relSingle = 0., absSingle = 0.;
    std::vector<long int> pivKept, pivSingle;       // carrier species of the repair that is kept
    std::vector<char> held( (size_t)L, 0 );         // species that a pass stopped at one of its limits

    for( long int pass = 0; pass < maxPass; pass++ )
    {
    std::vector<double> Xpass( amt, amt + L );      // undo target for THIS pass alone

    std::vector<double> C( (size_t)N );
    for( long int i = 0; i < N; i++ )
    {
        double c = pm.B[i];
        for( long int j = 0; j < L; j++ ) c -= pm.A[i + j*N] * amt[j];
        C[(size_t)i] = c;
    }

    // Rank-revealing pivot by modified Gram-Schmidt against an orthonormal basis of
    // the columns accepted so far. O(L*N^2), and only reached on a run that has
    // already failed its own mass-balance test.
    std::vector<long int> ord( (size_t)L );
    for( long int j = 0; j < L; j++ ) ord[(size_t)j] = j;
    // a species held at a limit by an earlier pass comes last, so other species carry the repair
    std::sort( ord.begin(), ord.end(),
               [amt, &held]( long int a, long int b )
               { return held[(size_t)a] != held[(size_t)b] ? held[(size_t)b] != 0 : amt[a] > amt[b]; } );

    std::vector<long int> piv;
    bool sameSelection = sel.N == N && !sel.taken.empty() && sel.seen.size() <= ord.size()
                         && std::equal( sel.seen.begin(), sel.seen.end(), ord.begin() );
    for( size_t t = 0; sameSelection && t < sel.seen.size(); t++ )
        sameSelection = std::equal( pm.A + sel.seen[t]*N, pm.A + (sel.seen[t]+1)*N, sel.cols.begin() + (long)t*N );
    if( sameSelection )
        piv = sel.taken;
    else
        sel = Selection();
    std::vector<double> Q, r( (size_t)N );
    for( size_t t = 0; t < ord.size() && (long int)piv.size() < N; t++ )
    {
        const long int j = ord[t];
        sel.seen.push_back( j );
        sel.cols.insert( sel.cols.end(), pm.A + j*N, pm.A + (j+1)*N );
        double nrm0 = 0.;
        for( long int i = 0; i < N; i++ )
        { r[(size_t)i] = pm.A[i + j*N]; nrm0 += r[(size_t)i]*r[(size_t)i]; }
        nrm0 = sqrt( nrm0 );
        if( !( nrm0 > 0. ) ) continue;
        const long int k = (long int)piv.size();
        for( long int c = 0; c < k; c++ )
        {
            double d = 0.;
            for( long int i = 0; i < N; i++ ) d += Q[(size_t)(c*N + i)] * r[(size_t)i];
            for( long int i = 0; i < N; i++ ) r[(size_t)i] -= d * Q[(size_t)(c*N + i)];
        }
        double nrm = 0.;
        for( long int i = 0; i < N; i++ ) nrm += r[(size_t)i]*r[(size_t)i];
        nrm = sqrt( nrm );
        if( nrm < 1e-8 * nrm0 ) continue;            // dependent on the set so far
        Q.resize( (size_t)((k+1)*N) );
        for( long int i = 0; i < N; i++ ) Q[(size_t)(k*N + i)] = r[(size_t)i] / nrm;
        piv.push_back( j );
    }
    if( (long int)piv.size() < N ) break;            // rank(A) < N - nothing to do
    if( !sameSelection ) { sel.N = N; sel.taken = piv; }

    // Ap * dy = C, Gaussian elimination with partial pivoting (row-major).
    bool singular = false;
    std::vector<double> M( (size_t)N*N ), rhs( C ), dy( (size_t)N, 0. );
    for( long int i = 0; i < N; i++ )
        for( long int c = 0; c < N; c++ )
            M[(size_t)(i*N + c)] = pm.A[i + piv[(size_t)c]*N];
    for( long int k = 0; k < N; k++ )
    {
        long int pk = k; double best = fabs( M[(size_t)(k*N + k)] );
        for( long int i = k+1; i < N; i++ )
        { const double v = fabs( M[(size_t)(i*N + k)] ); if( v > best ) { best = v; pk = i; } }
        if( !( best > 1e-300 ) ) { singular = true; break; }
        if( pk != k )
        {
            for( long int c = k; c < N; c++ )
                std::swap( M[(size_t)(k*N + c)], M[(size_t)(pk*N + c)] );
            std::swap( rhs[(size_t)k], rhs[(size_t)pk] );
        }
        for( long int i = k+1; i < N; i++ )
        {
            const double f = M[(size_t)(i*N + k)] / M[(size_t)(k*N + k)];
            if( f == 0. ) continue;
            for( long int c = k; c < N; c++ )
                M[(size_t)(i*N + c)] -= f * M[(size_t)(k*N + c)];
            rhs[(size_t)i] -= f * rhs[(size_t)k];
        }
    }
    if( singular ) break;
    for( long int k = N-1; k >= 0; k-- )
    {
        double sum = rhs[(size_t)k];
        for( long int c = k+1; c < N; c++ ) sum -= M[(size_t)(k*N + c)] * dy[(size_t)c];
        dy[(size_t)k] = sum / M[(size_t)(k*N + k)];
    }

    // Feasibility: a component that would go negative is clamped, and the acceptance test below
    // decides (a clamped step no longer satisfies Ap.dy = C exactly, so it is kept only if it
    // still strictly improves the worst relative residual). The number of clamped components
    // separates an ill-conditioned but solved projection from a carrier that ran out.
    long int nClampedPass = 0;
    for( long int c = 0; c < N; c++ )
    {
        const long int j = piv[(size_t)c];
        const double x = amt[j];
        // the lower bound is 0, or the species' own lower limit when it starts at or above it; the upper limit likewise
        const double lo = ( pm.DLL && pm.DLL[j] > 0. && x >= pm.DLL[j] ) ? pm.DLL[j] : 0.;
        if( x + dy[(size_t)c] < lo ) { dy[(size_t)c] = lo - x; nClampedPass++; held[(size_t)j] = 1; }
        else if( pm.DUL && x <= pm.DUL[j] && x + dy[(size_t)c] > pm.DUL[j] ) { dy[(size_t)c] = pm.DUL[j] - x; nClampedPass++; held[(size_t)j] = 1; }
    }

    // the charge residual before this pass; a clamped pass no longer solves the charge row exactly
    auto chargeResid = [&]() {
        double worst = 0.;
        for( long int i = N - pm.E; i < N; i++ )
        {
            double c = pm.B[i];
            for( long int j = 0; j < L; j++ ) c -= pm.A[i + j*N] * amt[j];
            worst = std::max( worst, fabs( c ) );
        }
        return worst; };
    const double chargeOld = nClampedPass ? chargeResid() : 0.;

    for( long int c = 0; c < N; c++ ) amt[piv[(size_t)c]] += dy[(size_t)c];

    double relNew = 0., absNew = 0.;
    native_trace_mb_of( pm, amt, i1, relNew, i2, absNew );
    bool chargeWorse = false;
    if( nClampedPass && pm.E > 0 )
    {   // a clamped pass may not add a charge imbalance above the balance tolerance of the largest element
        double bMax = 0.;
        for( long int i = 0; i < N - pm.E; i++ ) bMax = std::max( bMax, fabs( pm.B[i] ) );
        const double chargeNew = chargeResid();
        chargeWorse = chargeNew > chargeOld && chargeNew > pm.DHBM * bMax;
    }
    if( !( relNew < relCur ) || chargeWorse )   // this PASS did not help - undo this pass
    {
        for( long int j = 0; j < L; j++ ) amt[j] = Xpass[(size_t)j];
        break;
    }
    relCur = relNew; absCur = absNew;
    nClamped += nClampedPass; nPass++; improved = true; pivKept = piv;
    if( pass == 0 )                  // remember exactly what the old single pass gave
    { Xsingle.assign( amt, amt + L ); relSingle = relNew; absSingle = absNew; pivSingle = piv; }

    if( nClampedPass == 0 ) break;   // a clean solve leaves nothing for a further pass
    if( relCur < 1. ) break;         // the answer now passes its own mass-balance test
    }   // pass loop

    // Short of a full repair, fall back to the single-pass result (see "Bounded" above),
    // unless keepPartial.
    if( improved && !( relCur < 1. ) && !Xsingle.empty() && keepPartial )
    {
        if( nPass > 1 )
            native_trace_decide( "mbreproject-partialkept species=%ld passes=%ld "
                                 "relsingle=%.3e relkept=%.3e",
                                 (long)N, (long)nPass, relSingle, relCur );
    }
    else if( improved && !( relCur < 1. ) && !Xsingle.empty() )
    {
        // Diagnostic only - this record gates nothing; the discard below is unconditional.
        // Counts, for a discarded multi-pass repair, the ICs left with a single carrier and the
        // rank, compared with the single-pass result. O(N*L), only when the trace is open.
        if( nPass > 1 && native_trace_file() )
        {
            const double thr = std::min( pm.lowPosNum, pm.DcMinM );
            auto singleCarrierICs = [&]( const double* x ) {
                long int ns = 0;
                for( long int i = 0; i < N; i++ )
                {
                    long int c = 0;
                    for( long int j = 0; j < L && c < 2; j++ )
                        if( pm.A[i + j*N] != 0. && x[j] > thr ) c++;
                    if( c == 1 ) ns++;
                }
                return ns;
            };
            const long int singleS = singleCarrierICs( Xsingle.data() );
            const long int singleK = singleCarrierICs( amt );
            native_trace_decide( "mbreproject-partialdiscarded species=%ld passes=%ld "
                                 "relsingle=%.3e relkept=%.3e singlecarrier=%ld>%ld",
                                 (long)N, (long)nPass, relSingle, relCur, singleS, singleK );
        }
        for( long int j = 0; j < L; j++ ) amt[j] = Xsingle[(size_t)j];
        relCur = relSingle; absCur = absSingle; nPass = 1; pivKept = pivSingle;
    }

    if( !improved )
    {
        for( long int j = 0; j < L; j++ ) amt[j] = Xorig[(size_t)j];
        // DECIDE record of a repair that was computed and then reverted.
        native_trace_decide( "mbreproject-reverted species=%ld clamped=%ld relbefore=%.3e "
                             "absbefore=%.3e", (long)N, (long)nClamped, relOld, absOld );
        return false;
    }
    const double relNew = relCur, absNew = absCur;

    // Keep both amount vectors and everything derived from them consistent with
    // the repaired state - pm.pH, FVOL, IC and the rest come from
    // CalculateConcentrations. Whichever array was repaired, the other follows it.
    for( long int j = 0; j < L; j++ ) { pm.X[j] = amt[j]; pm.Y[j] = amt[j]; }
    if( refresh )
    {
        TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
        CalculateConcentrations( pm.X, pm.XF, pm.XFA );
    }

    // DECIDE record of a repair that fired.
    native_trace_decide( "mbreproject species=%ld passes=%ld clamped=%ld relbefore=%.3e "
                         "relafter=%.3e absbefore=%.3e absafter=%.3e",
                         (long)N, (long)nPass, (long)nClamped, relOld, relNew, absOld, absNew );
    if( relNew < 1. && !gems_logger->should_log( spdlog::level::debug ) )
        return true;

    // Names for the log: the worst element before and after, and the species that carried the repair.
    long int j1 = -1, j2 = -1; double relChk = 0., absChk = 0.;
    native_trace_mb_of( pm, amt, j1, relChk, j2, absChk );
    auto icName = []( const MULTI& m, long int i ) {
        return i >= 0 ? char_array_to_string( m.SB[i], MAXICNAME ) : std::string( "-" ); };
    std::string carriers;
    for( size_t t = 0; t < pivKept.size() && t < 10; t++ )
        carriers += ( t ? ", " : "" ) + char_array_to_string( pm.SM[pivKept[t]], MAXDCNAME );
    if( pivKept.size() > 10 ) carriers += ", ...";
    if( !( relNew < 1. ) )
        gems_logger->warn( "Mass balance is still off after repair (worst element {0}, {1:.1e}x its tolerance). "
                           "Try: a warm restart from this result (SIA, SOP or SHP), or raise the amount of the smallest "
                           "element {0} (xGEMS: Material.min_amount or the min_amount argument). The test allows a residual of "
                           "pa_DHB = {2:.0e} times the element's own amount, so a very small element is checked very strictly: "
                           "an element that is only a placeholder can be raised until the check passes, as long as the amount "
                           "stays negligible next to the real components. The 'less material than the floor' warning "
                           "(Optima modes) gives the smallest amount that clears the solver's floor.",
                           icName( pm, j1 ), relNew, pm.DHBM );
    else
        gems_logger->debug( "pa_MbReproject: mass balance repaired in {} pass(es) over {} species ({}), {} "
                            "component(s) clamped at zero. Worst relative residual {:.3e}x ({}) -> {:.3e}x "
                            "({}) its own tolerance; worst absolute {:.3e} ({}) -> {:.3e} ({}) mol.",
                            nPass, N, carriers, nClamped, relOld, icName( pm, i1 ), relNew, icName( pm, j1 ),
                            absOld, icName( pm, i2 ), absNew, icName( pm, j2 ) );
    return true;
}

// Element classes - see the declarations in ms_multi.h. One place computes them, so the
// zeroing's rebalance test and the CERT record agree on which IC is a default seed.
bool TMultiBase::ICIsNumericalTrace( long int i ) const
{
    if( !pm.B || i < 0 || i >= pm.N - pm.E ) return false;      // charge rows are never trace
    const BASE_PARAM* pa = base_param();
    if( !pa || !( pa->DHB > 0. ) ) return false;
    double sumB = 0.;                                            // SystemTotalMolesIC()'s sum: ordinary ICs
    for( long int k = 0; k < pm.N - pm.E; k++ ) sumB += pm.B[k];
    if( !( sumB > 0. ) ) return false;
    const double floorInt = optima_dc_floor( pa );
    // the IC's amount in the units the floor is expressed in; B/sum(B) is the same on internal and real amounts
    const double bInt = pa->DG > 1e-5 ? pm.B[i] * ( pa->DG / sumB ) : pm.B[i];
    return bInt * pa->DHB < floorInt;
}

bool TMultiBase::ICIsDefaultSeed( long int i ) const
{
    if( elementsOfInterest.empty() || !ICIsNumericalTrace( i ) ) return false;
    std::string s = char_array_to_string( pm.SB[i], MAXICNAME );
    s.erase( s.find_last_not_of( std::string( " \t\0", 3 ) ) + 1 );
    return std::find( elementsOfInterest.begin(), elementsOfInterest.end(), s ) == elementsOfInterest.end();
}

// SubFloorElementCheck - see the declaration in ms_multi.h. One warning per call, naming every sub-floor element.
void TMultiBase::SubFloorElementCheck( double dcFloor ) const
{
    subFloorNote.clear();   // each Optima call gives its own verdict; a later call that fits clears an earlier note
    const long int N = pm.N, L = pm.L;
    if( N < 1 || L < 1 || !pm.A || !pm.B || !( dcFloor > 0. ) ) return;
    const double toReal = pm.SizeFactor > 0. ? 1. / pm.SizeFactor : 1.;
    std::string report, shortList;
    long int nWarn = 0;
    double floorHint = std::numeric_limits<double>::infinity(), bulkHint = 0.;
    for( long int i = 0; i < N; i++ )
    {
        if( !( pm.B[i] > 0. ) ) continue;
        if( pm.ICC && ( pm.ICC[i] == IC_CHARGE || pm.ICC[i] == IC_VOLUME ) ) continue;
        double need = 0., stoich = 0., needDll = 0.;
        long int carriers = 0;
        for( long int j = 0; j < L; j++ )
        {
            const double a = pm.A[i + j*N];
            if( !( a > 0. ) ) continue;
            need += a * std::max( pm.DLL ? pm.DLL[j] : 0., dcFloor );
            needDll += a * ( pm.DLL ? pm.DLL[j] : 0. );
            stoich += a;
            carriers++;
        }
        if( carriers == 0 || need <= pm.B[i] ) continue;
        std::string name = char_array_to_string( pm.SB[i], MAXICNAME );
        name.erase( name.find_last_not_of( std::string( " \t\0", 3 ) ) + 1 );
        std::string tag;
        if( !elementsOfInterest.empty() )
            tag = ICIsDefaultSeed( i ) ? " [default seed]" : " [of interest]";
        report += fmt::format( "{}{}{}: {:.2g} mol, but its {} species must each hold at least {:.2g} mol, "
                               "{:.2g} mol of it in total", report.empty() ? "" : "; ", name, tag,
                               pm.B[i] * toReal, carriers, dcFloor * toReal, need * toReal );
        shortList += fmt::format( "{}{} {:.2g} mol", shortList.empty() ? "" : ", ", name, pm.B[i] * toReal );
        // max(DLL, f) <= DLL + f, so a floor f at most 0.1 (B - needDll) / stoich clears the element; if the lower limits
        // alone take its bulk, no floor clears it and there is no hint
        if( needDll < pm.B[i] )
            floorHint = std::min( floorHint, 0.1 * ( pm.B[i] - needDll ) / stoich );
        bulkHint = std::max( bulkHint, 10. * need * toReal );
        nWarn++;
    }
    if( !nWarn ) return;
    // The suggested amount as a fraction of everything in the system, so the user can judge that it is insignificant.
    double totalReal = 0.;
    for( long int i = 0; i < N; i++ )
        if( pm.B[i] > 0. && !( pm.ICC && ( pm.ICC[i] == IC_CHARGE || pm.ICC[i] == IC_VOLUME ) ) )
            totalReal += pm.B[i] * toReal;
    const double fraction = totalReal > 0. ? bulkHint / totalReal : 0.;
    const bool floorHelps = std::isfinite( floorHint );
    gems_logger->warn(
        "Optima: {0} element(s) have less material than the solver's floor amount allows. Their mass "
        "balance is then fixed afterwards, so their amounts and pH/Eh may be wrong (native modes are not "
        "affected). To avoid it, raise the amount of each of these elements to about {1:.1g} mol or more: that "
        "is the smallest amount that clears the floor, and it is only {4:.0e} of the {5:.3g} mol in the whole system. "
        "If the amount is a minimum that the program added for an element you did not specify, raise that minimum "
        "(xGEMS: Material.min_amount or the min_amount argument of equilibrate/setB/clear, default 1e-11 mol); "
        "or remove the element if it is a placeholder{2}. Elements: {3}",
        nWarn, bulkHint, floorHelps ? fmt::format( "; or set pa_OptimaDcFloor to {:.1g} or lower (in the project's -ipm file; "
                                                   "not in GEMS)", floorHint ) : std::string(),
        report, fraction, totalReal );
    subFloorNote = fmt::format( "{} element(s) have less material than the Optima floor amount allows ({}). The Optima answer can then "
                                "have wrong saturation indices for their phases, and a GEMS3K IPM call can fail when Optima must finish it. "
                                "Raise each of these elements to about {:.1g} mol{}.",
                                nWarn, shortList, bulkHint,
                                floorHelps ? fmt::format( ", or set pa_OptimaDcFloor to {:.1g} or lower", floorHint ) : std::string() );
}

// EnergyDeterminacyCheck: is each present phase's amount actually fixed by the energy?
// Warns when a present phase's amount is not fixed to pa_DeterminacyWarn (0 = skipped).
//
// Model. Moving present phase k by t mol while keeping A.x = b costs at least
//     E(t) = (1/2) t^2 / c_k,
// c_k the phase's compliance - the cheapest way to move k with every other species free to
// compensate under A dn = 0. Answers whose energies differ by less than the energy resolution
// eps_G are indistinguishable, so k's amount is fixed only to dn_k = sqrt( 2 eps_G c_k ).
//
// Curvature. A species of a multi-component phase has ideal curvature 1/x_j; a pure phase has
// none of its own, so pure phases are free variables.
//
// With S the active multi-component species (weights X_S), P the active pure phases,
//     K0 = [ A_S X_S A_S'   A_P ]        v_k = [ A_S X_S g_S ]      w_k = g_S' X_S g_S
//          [ A_P'           0   ]              [ g_P         ]
// for phase k's indicator g = (g_S, g_P), eliminating the border of the least-energy KKT system
// gives c_k = w_k - v_k' K0^-1 v_k (>= 0). One factorisation of K0, size N + |P|, then one solve
// per present phase. c_k == 0 means k is pinned by mass balance alone.
//
// When K0 is singular there are two causes:
//  (a) A_P z = 0 - pure phases with dependent stoichiometries: moving along z costs nothing, so
//      every pure phase with z_q != 0 has an amount the energy does not fix at all. A phase q is
//      degenerate iff dropping it does not lower rank(A_P); these are named, a maximal
//      independent subset stays in K0, and every other phase is still checked.
//  (b) A_S' y = A_P' y = 0 - a redundant IC row over the active species (e.g. the charge row as
//      the valence sum of the element rows); such rows are dropped before assembly.
// Both selections are greedy Gram-Schmidt on the unweighted stoichiometry at 1e-9 relative.
// A pivot below m*DBL_EPSILON of its original column scale is then reported as
// `determinacy-singular` and the check makes no statement.
//
// Energy resolution: eps_G = DBL_EPSILON * sum_j |x_j mu_j| (RT units), the rounding floor of G,
// mu_j = sum_i a_ij u_i. Species pinned at a kinetic bound (DLL/DUL) are excluded.
// Read-only: nothing here writes solver state.
void TMultiBase::EnergyDeterminacyCheck()
{
    const long int N = pm.N, L = pm.L, FI = pm.FI, FIs = pm.FIs;
    if( N < 1 || L < 1 || FI < 1 || !pm.A || !pm.X || !pm.U || !pm.L1 ) return;
    const bool probe = getenv( "GEMS3K_DETERMINACY_PROBE" ) != nullptr;
    const double warnRel = (double)base_param()->DeterminacyWarn;
    if( !( warnRel > 0. ) && !probe ) return;       // off: costs nothing

    std::vector<long int> phaseOf( (size_t)L, -1 );
    for( long int k = 0, jb = 0; k < FI; jb += pm.L1[k], k++ )
        for( long int j = jb; j < jb + pm.L1[k] && j < L; j++ ) phaseOf[(size_t)j] = k;

    std::vector<char> act( (size_t)L, 0 );
    double gabs = 0.;
    for( long int j = 0; j < L; j++ )
    {
        const double x = pm.X[j];
        if( !( x > 0. ) || phaseOf[(size_t)j] < 0 ) continue;
        if( pm.DUL && pm.DUL[j] < 1e6 && x >= pm.DUL[j] * ( 1. - 1e-9 ) ) continue;
        if( pm.DLL && pm.DLL[j] > 0. && x <= pm.DLL[j] * ( 1. + 1e-9 ) ) continue;
        act[(size_t)j] = 1;
        gabs += fabs( x * DC_DualChemicalPotential( pm.U, pm.A + j*N, pm.NR, j ) );
    }
    const double epsG = std::numeric_limits<double>::epsilon() * gabs;
    if( !( epsG > 0. ) ) return;

    // Greedy rank-revealing selection (see the header comment): keep vecs[i] iff its Gram-Schmidt
    // residual against the vectors already kept exceeds 1e-9 of its own norm.
    auto independentSubset = []( const std::vector<std::vector<double>>& vecs ) {
        std::vector<std::vector<double>> Q;
        std::vector<char> keep( vecs.size(), 0 );
        for( size_t i = 0; i < vecs.size(); i++ )
        {
            std::vector<double> r = vecs[i];
            double n0 = 0.;
            for( double e : r ) n0 += e*e;
            n0 = sqrt( n0 );
            if( !( n0 > 0. ) ) continue;
            for( int pass = 0; pass < 2; pass++ )          // twice is enough (Kahan-Parlett)
                for( const auto& q : Q )
                {
                    double d = 0.;
                    for( size_t t = 0; t < r.size(); t++ ) d += q[t] * r[t];
                    for( size_t t = 0; t < r.size(); t++ ) r[t] -= d * q[t];
                }
            double n1 = 0.;
            for( double e : r ) n1 += e*e;
            n1 = sqrt( n1 );
            if( n1 > 1e-9 * n0 )
            {
                for( double& e : r ) e /= n1;
                Q.push_back( std::move( r ) );
                keep[i] = 1;
            }
        }
        return keep;
    };

    std::vector<long int> actCols, Pall, rows;
    for( long int j = 0; j < L; j++ )
        if( act[(size_t)j] )
        {
            actCols.push_back( j );
            if( phaseOf[(size_t)j] >= FIs ) Pall.push_back( j );
        }

    // (b) IC rows: those touching an active species, minus any redundant over the active species.
    {
        std::vector<long int> cand;
        std::vector<std::vector<double>> rv;
        for( long int r = 0; r < N; r++ )
        {
            std::vector<double> row( actCols.size() );
            bool nz = false;
            for( size_t c = 0; c < actCols.size(); c++ )
                if( ( row[c] = pm.A[r + actCols[c]*N] ) != 0. ) nz = true;
            if( nz ) { cand.push_back( r ); rv.push_back( std::move( row ) ); }
        }
        const std::vector<char> keep = independentSubset( rv );
        for( size_t i = 0; i < cand.size(); i++ ) if( keep[i] ) rows.push_back( cand[i] );
        if( probe && rows.size() < cand.size() )
            fprintf( stderr, "DETPROBE redundant-rows=%ld of %ld\n", (long)( cand.size() - rows.size() ), (long)cand.size() );
    }
    const long int n = (long int)rows.size();
    if( n < 1 ) return;
    auto A = [&]( long int r, long int j ) { return pm.A[rows[(size_t)r] + j*N]; };
    auto trimmedPhaseName = [&]( long int k ) {
        // feeds comma-joined DECIDE payloads - see trace_safe_name()
        return trace_safe_name( char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) );
    };

    // (a) Pure phases: a maximal independent subset P goes into K0; a phase is DEGENERATE iff
    // removing it does not lower rank(A_P), i.e. it lies on some null vector of A_P.
    std::vector<long int> P;
    std::vector<char> degenerate( (size_t)FI, 0 );
    long int nDegenerate = 0;
    {
        auto colsOf = [&]( long int skip ) {
            std::vector<std::vector<double>> cv;
            for( size_t q = 0; q < Pall.size(); q++ )
            {
                if( (long int)q == skip ) continue;
                std::vector<double> col( (size_t)n );
                for( long int r = 0; r < n; r++ ) col[(size_t)r] = A( r, Pall[q] );
                cv.push_back( std::move( col ) );
            }
            return cv;
        };
        const std::vector<char> keep = independentSubset( colsOf( -1 ) );
        long int rank = 0;
        for( size_t q = 0; q < Pall.size(); q++ ) if( keep[q] ) { P.push_back( Pall[q] ); rank++; }
        if( rank < (long int)Pall.size() )
        {
            std::string names;
            for( size_t q = 0; q < Pall.size(); q++ )
            {
                long int rq = 0;
                for( char f : independentSubset( colsOf( (long int)q ) ) ) rq += f;
                const long int k = phaseOf[(size_t)Pall[q]];
                if( rq == rank && !degenerate[(size_t)k] )
                {
                    degenerate[(size_t)k] = 1;
                    nDegenerate++;
                    names += ( names.empty() ? "" : "," ) + trimmedPhaseName( k );
                }
            }
            native_trace_decide( "determinacy-degenerate purephases=%ld rank=%ld phases=%s",
                                 (long)Pall.size(), rank, names.c_str() );
            if( probe ) fprintf( stderr, "DETPROBE degenerate purephases=%ld rank=%ld phases=%s\n",
                                 (long)Pall.size(), rank, names.c_str() );
        }
    }
    const long int p = (long int)P.size(), m = n + p;

    std::vector<double> K( (size_t)(m*m), 0. );
    for( long int j = 0; j < L; j++ )
    {
        if( !act[(size_t)j] || phaseOf[(size_t)j] >= FIs ) continue;
        for( long int r = 0; r < n; r++ )
        {
            const double ar = A( r, j );
            if( ar != 0. ) for( long int c = 0; c < n; c++ ) K[(size_t)(r*m + c)] += pm.X[j] * ar * A( c, j );
        }
    }
    for( long int q = 0; q < p; q++ )
        for( long int r = 0; r < n; r++ )
            K[(size_t)(r*m + n+q)] = K[(size_t)((n+q)*m + r)] = A( r, P[(size_t)q] );

    // LU with partial pivoting; a pivot below m*DBL_EPSILON of its ORIGINAL column's scale is
    // singular (see the header comment - both structural causes were removed above).
    std::vector<double> colScale( (size_t)m, 0. );
    for( long int c = 0; c < m; c++ )
        for( long int i = 0; i < m; i++ ) colScale[(size_t)c] = std::max( colScale[(size_t)c], fabs( K[(size_t)(i*m + c)] ) );
    const double pivTol = (double)m * std::numeric_limits<double>::epsilon();
    std::vector<long int> perm( (size_t)m );
    for( long int i = 0; i < m; i++ ) perm[(size_t)i] = i;
    for( long int c = 0; c < m; c++ )
    {
        long int pc = c; double best = 0.;
        for( long int i = c; i < m; i++ )
        { const double v = fabs( K[(size_t)(i*m + c)] ); if( v > best ) { best = v; pc = i; } }
        if( !( best > 1e-300 ) || !( best > pivTol * colScale[(size_t)c] ) )
        {
            native_trace_decide( "determinacy-singular species=%ld purephases=%ld", (long)n, (long)p );
            if( probe ) fprintf( stderr, "DETPROBE singular=1 n=%ld p=%ld col=%ld relpivot=%.3e\n", (long)n, (long)p, (long)c,
                                 colScale[(size_t)c] > 0. ? best / colScale[(size_t)c] : 0. );
            return;
        }
        if( pc != c )
        {
            for( long int cc = 0; cc < m; cc++ ) std::swap( K[(size_t)(c*m + cc)], K[(size_t)(pc*m + cc)] );
            std::swap( perm[(size_t)c], perm[(size_t)pc] );
        }
        for( long int i = c+1; i < m; i++ )
        {
            const double f = ( K[(size_t)(i*m + c)] /= K[(size_t)(c*m + c)] );
            if( f != 0. ) for( long int cc = c+1; cc < m; cc++ ) K[(size_t)(i*m + cc)] -= f * K[(size_t)(c*m + cc)];
        }
    }

    long int nWarn = 0; double worstRel = 0.; long int kWorst = -1;
    std::string listed, listedDegenerate;
    long int nListedDegenerate = 0, nListedOther = 0;
    std::vector<double> v( (size_t)m ), z( (size_t)m );
    for( long int k = 0, jb = 0; k < FI; jb += pm.L1[k], k++ )
    {
        const long int je = std::min( jb + pm.L1[k], L );
        double w = 0., nk = 0.; bool present = false;
        std::fill( v.begin(), v.end(), 0. );
        for( long int j = jb; j < je; j++ )
        {
            if( !act[(size_t)j] ) continue;
            present = true; nk += pm.X[j];
            if( k < FIs )
            { w += pm.X[j]; for( long int r = 0; r < n; r++ ) v[(size_t)r] += pm.X[j] * A( r, j ); }
        }
        if( !present ) continue;
        if( degenerate[(size_t)k] )
        {
            // Not fixed at all (cause (a) above): no c_k is computed. Listed first, so the
            // 8-name cap never hides it.
            if( warnRel > 0. )
            {
                if( nListedDegenerate++ < 8 )
                    listedDegenerate += ( listedDegenerate.empty() ? "" : ", " ) + trimmedPhaseName( k )
                                     + " (interchangeable)";
                nWarn++;
            }
            continue;
        }
        if( k >= FIs )
            for( long int q = 0; q < p; q++ ) if( phaseOf[(size_t)P[(size_t)q]] == k ) v[(size_t)(n+q)] = 1.;

        for( long int i = 0; i < m; i++ ) z[(size_t)i] = v[(size_t)perm[(size_t)i]];
        for( long int i = 0; i < m; i++ )
            for( long int c = 0; c < i; c++ ) z[(size_t)i] -= K[(size_t)(i*m + c)] * z[(size_t)c];
        for( long int i = m-1; i >= 0; i-- )
        {
            for( long int c = i+1; c < m; c++ ) z[(size_t)i] -= K[(size_t)(i*m + c)] * z[(size_t)c];
            z[(size_t)i] /= K[(size_t)(i*m + i)];
        }
        double vKv = 0.;
        for( long int i = 0; i < m; i++ ) vKv += v[(size_t)i] * z[(size_t)i];
        const double ck  = std::max( w - vKv, 0. );
        const double rel = sqrt( 2. * epsG * ck ) / nk;
        const std::string name = trimmedPhaseName( k );

        if( probe )
            fprintf( stderr, "DETPROBE phase=%s class=%c pure=%d n=%.6e rel=%.3e c=%.3e epsG=%.3e\n",
                     name.c_str(), pm.PHC ? pm.PHC[k] : '?', (int)( k >= FIs ), nk, rel, ck, epsG );
        if( warnRel > 0. && rel >= warnRel )
        {
            // rel >= 1: the energy cannot even say whether the phase is present; named as such.
            if( nListedOther++ < 8 )
                listed += ( listed.empty() ? "" : ", " ) + name
                        + ( rel >= 1. ? std::string( " (presence)" ) : fmt::format( " ({:.2g} %)", 100. * rel ) );
            nWarn++;
            if( rel > worstRel ) { worstRel = rel; kWorst = k; }
        }
    }

    if( nWarn > 0 )
    {
        if( !listedDegenerate.empty() )
        {
            listed = listedDegenerate + ( listed.empty() ? "" : ", " ) + listed;
            worstRel = std::numeric_limits<double>::infinity();
        }
        const std::string worstTxt = nDegenerate > 0
            ? fmt::format( "whose amount is not fixed AT ALL: {} present pure phase(s) have stoichiometries that "
                           "compensate one another exactly (e.g. the same substance entered twice), so only their "
                           "combination is determined", nDegenerate )
            : worstRel >= 1.
            ? std::string( "whose amount lies inside its own energy resolution, so even its PRESENCE is undetermined" )
            : fmt::format( "fixed only to +-{:.2g} %", 100. * worstRel );
        if( nDegenerate > 0 ) kWorst = -1;
        // once per system: a process repeats the same note at every step
        const bool firstTime = first_note_for_system( char_array_to_string( pm.stkey, EQ_RKLEN ).c_str(), "undetermined" );
        auto notFixedLog = [&]( spdlog::level::level_enum lvl ) {
            gems_logger->log( lvl,
            "Some phase amounts are not fixed by the energy: {} phase(s) are determined only to worse than "
            "{:.0f} % (worst: {}, {}). Other values are equally valid, so treat these amounts as "
            "approximate. Phases: {}",
            nWarn, 100. * warnRel,
            kWorst >= 0 ? trimmedPhaseName( kWorst ) : std::string( "an interchangeable phase" ), worstTxt, listed ); };
        notFixedLog( firstTime ? spdlog::level::warn : spdlog::level::debug );
        native_trace_decide( "undetermined phases=%ld threshold=%.0e worst=%.2e list=%s",
                             (long)nWarn, warnRel, worstRel, listed.c_str() );
    }
}

// SupersaturatedAbsentSolution: reads the exact indexes that ReportAbsentPhaseIndexes() wrote for absent solution phases.
// A phase above pa_DF should be present, so a result without it is wrong. Same filters as WarmAbsentSolutionCheck().
long int TMultiBase::SupersaturatedAbsentSolution( bool gated, double limit )
{
    if( !( limit > 0. ) ) limit = base_param()->DF;
    if( ( gated && base_param()->IpmWarmAbsent < 2 ) || !pm.Falp || !pm.XF || !pm.L1 || !pm.U || !pm.A || !pm.G0 )
        return -1;
    WarmRedox redox( *this );
    long int kWorst = -1;
    for( long int k = 0, p0 = 0; k < pm.FIs; p0 += pm.L1[k], k++ )
    {
        if( !( pm.L1[k] > 1 && pm.XF[k] <= pm.DSM && pm.Falp[k] > limit ) )
            continue;
        bool canGrow = !pm.DUL;
        for( long int j = p0; j < p0 + pm.L1[k] && !canGrow; j++ )
            canGrow = pm.DUL[j] > pm.X[j] * ( 1. + 1e-9 );
        if( !canGrow )
            continue;
        bool anyRedox = false;
        double sum = 0.;
        for( long int j = p0; j < p0 + pm.L1[k]; j++ )
        {
            if( redox.undetermined( j ) ) { anyRedox = true; continue; }
            double mu = -pm.G0[j] - ( pm.fDQF ? pm.fDQF[j] : 0. );
            for( long int i = 0; i < pm.N; i++ ) mu += pm.A[ i + j*pm.N ] * pm.U[i];
            sum += std::exp( std::min( mu, 700. ) );
        }
        if( anyRedox && !( sum > 0. && std::log10( sum ) > limit ) )
            continue;
        if( kWorst < 0 || pm.Falp[k] > pm.Falp[kWorst] ) kWorst = k;
    }
    return kWorst;
}

// MakeupDeterminacyCheck: is the make-up of each present solution phase fixed by the energy?
// For a phase whose model can be evaluated alone, the exchanges of its members that keep the phase's element
// content (the null space Z of its stoichiometry over members above 1e-6 of the phase, orthonormal columns)
// leave every other phase unchanged. Along a unit exchange z the energy changes by (1/2) t^2 z'Hz (RT units), with
//     H z = z/n - (sum z)/N_k + (d lnGamma/d n) z     (the last term by a central difference).
// The least curvature lambda of Z'HZ fixes the exchange only to t = sqrt( 2 eps_G / lambda ) mol; t / N_k is
// compared with pa_DeterminacyWarn. eps_G as in EnergyDeterminacyCheck(). The model state is put back.
void TMultiBase::MakeupDeterminacyCheck()
{
    const long int N = pm.N, L = pm.L, FIs = pm.FIs;
    const bool probe = getenv( "GEMS3K_DETERMINACY_PROBE" ) != nullptr;
    const double warnRel = (double)base_param()->DeterminacyWarn;
    if( ( !( warnRel > 0. ) && !probe ) || N < 1 || L < 1 || FIs < 1 || !pm.A || !pm.X || !pm.U || !pm.L1
        || !pm.Wx || !pm.lnGam || !pm.XF || !phSolMod )
        return;
    auto active = [&]( long int j ) {
        const double x = pm.X[j];
        if( !( x > 0. ) ) return false;
        if( pm.DUL && pm.DUL[j] < 1e6 && x >= pm.DUL[j] * ( 1. - 1e-9 ) ) return false;
        if( pm.DLL && pm.DLL[j] > 0. && x <= pm.DLL[j] * ( 1. + 1e-9 ) ) return false;
        return true;
    };
    double gabs = 0.;
    for( long int j = 0; j < L; j++ )
        if( active( j ) ) gabs += fabs( pm.X[j] * DC_DualChemicalPotential( pm.U, pm.A + j*N, pm.NR, j ) );
    const double epsG = std::numeric_limits<double>::epsilon() * gabs;
    if( !( epsG > 0. ) ) return;

    // the trial model calls write these; all are put back at the end
    struct Save { double* p; std::vector<double> v; };
    std::vector<Save> saved;
    auto keep = [&saved]( double* p, long int m ) { if( p && m > 0 ) saved.push_back( { p, std::vector<double>( p, p + m ) } ); };
    keep( pm.Wx, L );  keep( pm.lnGam, L );  keep( pm.lnGmo, L );  keep( pm.Gamma, L );  keep( pm.FitVar, 5 );
    const std::vector<double> smoothD = smoothPrevD_; const long int smoothIT = smoothPrevIT_; const std::vector<long int> smoothF = smoothFlips_;

    long int nWarn = 0; double worstRel = 0.; std::string listed, worstName, worstPair; bool worstFlat = false;
    for( long int k = 0, p0 = 0; k < FIs; p0 += pm.L1[k], k++ )
    {
        const long int n = pm.L1[k], p1 = std::min( p0 + n, L );
        if( n < 2 || !( pm.XF[k] > pm.DSM ) || !PhaseModelAlone( k ) ) continue;
        double Nk = 0.;
        for( long int j = p0; j < p1; j++ ) Nk += std::max( pm.X[j], 0. );
        if( !( Nk > 0. ) ) continue;
        std::vector<long int> mem;   // members that take part in the exchanges
        for( long int j = p0; j < p1; j++ ) if( active( j ) && pm.X[j] >= 1e-6 * Nk ) mem.push_back( j );
        const long int na = (long int)mem.size();
        if( na < 2 ) continue;
        // orthonormal basis of the row space of the phase's stoichiometry, then its complement
        std::vector<std::vector<double>> Q, Z;
        auto residual = [na]( std::vector<double> r, const std::vector<std::vector<double>>& B ) {
            for( const auto& q : B ) { double d = 0.; for( long int a = 0; a < na; a++ ) d += r[(size_t)a] * q[(size_t)a];
                                       for( long int a = 0; a < na; a++ ) r[(size_t)a] -= d * q[(size_t)a]; }
            return r; };
        auto norm = [na]( const std::vector<double>& r ) { double s = 0.; for( long int a = 0; a < na; a++ ) s += r[(size_t)a] * r[(size_t)a]; return sqrt( s ); };
        for( long int i = 0; i < N; i++ )
        {
            std::vector<double> r( (size_t)na );
            for( long int a = 0; a < na; a++ ) r[(size_t)a] = pm.A[i + mem[(size_t)a]*N];
            const double n0 = norm( r ); if( !( n0 > 0. ) ) continue;
            r = residual( r, Q ); const double n1 = norm( r );
            if( n1 > 1e-9 * n0 ) { for( double& e : r ) e /= n1; Q.push_back( r ); }
        }
        for( long int b = 0; b < na; b++ )
        {
            std::vector<double> r( (size_t)na, 0. ); r[(size_t)b] = 1.;
            r = residual( residual( r, Q ), Z ); const double n1 = norm( r );
            if( n1 > 1e-6 ) { for( double& e : r ) e /= n1; Z.push_back( r ); }
        }
        const long int nz = (long int)Z.size();
        if( nz < 1 ) continue;

        // H z for each basis exchange, from one model call per exchange
        const char smod = pm.sMod[k][SPHAS_TYP];
        std::vector<std::vector<double>> HZ( (size_t)nz, std::vector<double>( (size_t)na ) );
        bool ok = true;
        try
        {
            // central difference; the step moves the smallest member by at most 1e-4 of its amount
            double xmin = Nk;
            for( long int j : mem ) xmin = std::min( xmin, pm.X[j] );
            const double h = 1e-4 * xmin;
            std::vector<double> gp( (size_t)na );
            for( long int b = 0; b < nz; b++ )
            {
                const std::vector<double>& z = Z[(size_t)b];
                double sz = 0.; for( double e : z ) sz += e;
                for( int sgn = 1; sgn >= -1; sgn -= 2 )
                {
                    const double Nt = Nk + sgn * h * sz;
                    for( long int j = p0; j < p1; j++ ) { pm.Wx[j] = std::max( pm.X[j], 0. ) / Nt; pm.lnGam[j] = 0.; }
                    for( long int a = 0; a < na; a++ ) pm.Wx[mem[(size_t)a]] = ( pm.X[mem[(size_t)a]] + sgn * h * z[(size_t)a] ) / Nt;
                    SolModActCoeff( k, smod );
                    if( sgn > 0 ) for( long int a = 0; a < na; a++ ) gp[(size_t)a] = pm.lnGam[mem[(size_t)a]];
                }
                for( long int a = 0; a < na; a++ )
                {
                    const long int j = mem[(size_t)a];
                    HZ[(size_t)b][(size_t)a] = z[(size_t)a] / pm.X[j] - sz / Nk + ( gp[(size_t)a] - pm.lnGam[j] ) / ( 2. * h );
                }
            }
        }
        catch( ... ) { ok = false; }
        try
        {   // the model holds the final composition again
            for( long int j = p0; j < p1; j++ ) { pm.Wx[j] = std::max( pm.X[j], 0. ) / Nk; pm.lnGam[j] = 0.; }
            SolModActCoeff( k, smod );
        }
        catch( ... ) {}
        if( !ok ) continue;

        // least curvature of M = Z'HZ (symmetric part), by cyclic Jacobi rotations
        std::vector<double> M( (size_t)(nz*nz) ), V( (size_t)(nz*nz), 0. );
        for( long int r = 0; r < nz; r++ )
            for( long int c = 0; c < nz; c++ )
            {
                double s1 = 0., s2 = 0.;
                for( long int a = 0; a < na; a++ ) { s1 += Z[(size_t)r][(size_t)a] * HZ[(size_t)c][(size_t)a];
                                                     s2 += Z[(size_t)c][(size_t)a] * HZ[(size_t)r][(size_t)a]; }
                M[(size_t)(r*nz + c)] = 0.5 * ( s1 + s2 );
            }
        double meanDiag = 0., idealScale = 0.;   // idealScale: mean ideal-mixing curvature sum z^2/n of the exchanges
        for( long int r = 0; r < nz; r++ )
        {
            V[(size_t)(r*nz + r)] = 1.; meanDiag += fabs( M[(size_t)(r*nz + r)] ) / nz;
            for( long int a = 0; a < na; a++ ) idealScale += Z[(size_t)r][(size_t)a] * Z[(size_t)r][(size_t)a] / pm.X[mem[(size_t)a]] / nz;
        }
        for( int sweep = 0; sweep < 50; sweep++ )
        {
            double off = 0.;
            for( long int r = 0; r < nz; r++ ) for( long int c = r+1; c < nz; c++ ) off += M[(size_t)(r*nz + c)] * M[(size_t)(r*nz + c)];
            if( !( off > 1e-30 * meanDiag * meanDiag ) ) break;
            for( long int p = 0; p < nz; p++ )
                for( long int q = p+1; q < nz; q++ )
                {
                    const double apq = M[(size_t)(p*nz + q)];
                    if( apq == 0. ) continue;
                    const double th = 0.5 * atan2( 2. * apq, M[(size_t)(q*nz + q)] - M[(size_t)(p*nz + p)] );
                    const double cs = cos( th ), sn = sin( th );
                    for( long int i = 0; i < nz; i++ )
                    {
                        const double mip = M[(size_t)(i*nz + p)], miq = M[(size_t)(i*nz + q)];
                        M[(size_t)(i*nz + p)] = cs * mip - sn * miq; M[(size_t)(i*nz + q)] = sn * mip + cs * miq;
                    }
                    for( long int i = 0; i < nz; i++ )
                    {
                        const double mpi = M[(size_t)(p*nz + i)], mqi = M[(size_t)(q*nz + i)];
                        M[(size_t)(p*nz + i)] = cs * mpi - sn * mqi; M[(size_t)(q*nz + i)] = sn * mpi + cs * mqi;
                    }
                    for( long int i = 0; i < nz; i++ )
                    {
                        const double vip = V[(size_t)(i*nz + p)], viq = V[(size_t)(i*nz + q)];
                        V[(size_t)(i*nz + p)] = cs * vip - sn * viq; V[(size_t)(i*nz + q)] = sn * vip + cs * viq;
                    }
                }
        }
        long int e = 0;
        for( long int r = 1; r < nz; r++ ) if( M[(size_t)(r*nz + r)] < M[(size_t)(e*nz + e)] ) e = r;
        const double lam = M[(size_t)(e*nz + e)];
        const bool flat = !( lam > 1e-3 * idealScale );   // no curvature above the noise of the difference
        const double rel = flat ? std::numeric_limits<double>::infinity() : sqrt( 2. * epsG / lam ) / Nk;
        // the two members that move most along the least-curved exchange
        std::vector<double> d( (size_t)na, 0. );
        for( long int r = 0; r < nz; r++ ) for( long int a = 0; a < na; a++ ) d[(size_t)a] += V[(size_t)(r*nz + e)] * Z[(size_t)r][(size_t)a];
        long int a1 = 0, a2 = -1;
        for( long int a = 1; a < na; a++ ) if( fabs( d[(size_t)a] ) > fabs( d[(size_t)a1] ) ) a1 = a;
        for( long int a = 0; a < na; a++ ) if( a != a1 && ( a2 < 0 || fabs( d[(size_t)a] ) > fabs( d[(size_t)a2] ) ) ) a2 = a;
        const std::string name = trace_safe_name( char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) );
        const std::string pair = trace_safe_name( char_array_to_string( pm.SM[mem[(size_t)a1]], MAXDCNAME ) ) + "/"
                               + trace_safe_name( char_array_to_string( pm.SM[mem[(size_t)a2]], MAXDCNAME ) );
        if( probe )
            fprintf( stderr, "DETPROBE makeup phase=%s members=%ld exchanges=%ld lambda=%.3e ideal=%.3e rel=%.3e pair=%s\n",
                     name.c_str(), na, nz, lam, idealScale, rel, pair.c_str() );
        if( probe )
            for( long int a = 0; a < na; a++ )
                fprintf( stderr, "DETPROBE makeup-dir phase=%s member=%s d=%+.6e\n", name.c_str(),
                         trace_safe_name( char_array_to_string( pm.SM[mem[(size_t)a]], MAXDCNAME ) ).c_str(), d[(size_t)a] );
        if( warnRel > 0. && rel >= warnRel )
        {
            nWarn++;
            listed += ( listed.empty() ? "" : ", " ) + name + ( flat ? std::string( " (not fixed)" ) : fmt::format( " ({:.2g} %)", 100. * rel ) );
            if( rel > worstRel || worstName.empty() ) { worstRel = rel; worstName = name; worstPair = pair; worstFlat = flat; }
        }
    }
    for( const Save& c : saved ) std::copy( c.v.begin(), c.v.end(), c.p );
    smoothPrevD_ = smoothD; smoothPrevIT_ = smoothIT; smoothFlips_ = smoothF;
    if( nWarn == 0 ) return;
    const bool firstTime = first_note_for_system( char_array_to_string( pm.stkey, EQ_RKLEN ).c_str(), "undetermined-makeup" );
    gems_logger->log( firstTime ? spdlog::level::warn : spdlog::level::debug,
        "The make-up of {} solution phase(s) is not fixed by the energy (worst: {}, {}). Its members can be exchanged "
        "(mainly {}) with no measurable change of G. The phase amount and its element content are valid. The split "
        "between the members, and properties that depend on it (for example the volume), are approximate. Phases: {}",
        nWarn, worstName, worstFlat ? std::string( "not fixed at all" ) : fmt::format( "fixed only to +-{:.2g} %", 100. * worstRel ),
        worstPair, listed );
    native_trace_decide( "undetermined-makeup phases=%ld threshold=%.0e worst=%.2e list=%s",
                         (long)nWarn, warnRel, worstFlat ? 1e300 : worstRel, listed.c_str() );
}

// A solid phase at a trace amount barely moves, because each step is scaled by the amount itself.
// If it still tends to grow at the end, the answer may stop short of equilibrium: say so. A single solid
// left out while it would form (stability index below the insertion threshold) is treated the same way.
/// Trace polish after a native solve. The IPM steps move a trace species or a trace solid very little, and the stopping test
/// weighs species by amount, so a trace element can end far from equilibrium while the major elements are right.
/// Each trace element is solved again on its own, with the potentials of all other elements fixed: its dissolved and sorbed
/// species follow from its potential, and a pure solid that contains it caps that potential at saturation and takes the rest.
/// The small change of the major balances is then corrected. The result is kept only if G does not rise and the mass
/// balance does not get worse. fracTrace: an element is trace below this fraction of the total amount of the system.
bool TMultiBase::TracePolish( double fracTrace )
{
    if( pm.MK || pm.PZ || !( fracTrace > 0. ) || !pm.A || !pm.U || !pm.G || !pm.L1 )
        return false;
    const long int N = pm.N, L = pm.L;
    // Phase totals as the solver left them, put back whenever nothing is kept.
    const std::vector<double> xfIn( pm.XF, pm.XF + pm.FI ), xfaIn( pm.XFA, pm.XFA + pm.FIs );
    auto putBackTotals = [&]() { std::copy( xfIn.begin(), xfIn.end(), pm.XF ); std::copy( xfaIn.begin(), xfaIn.end(), pm.XFA ); };
    TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
    double tot = 0.;
    for( long int j = 0; j < L; j++ ) if( pm.X[j] > 0. ) tot += pm.X[j];
    std::vector<char> trace( (size_t)N, 0 );
    long int nTrace = 0;
    for( long int i = 0; i < N; i++ )
    {
        const char c = pm.ICC ? pm.ICC[i] : 0;
        if( c == IC_CHARGE || c == IC_VOLUME || c == IC_HYDROGEN || c == IC_OXYGEN || c == IC_ADDIT || c == IC_SITE ) continue;
        if( pm.B[i] > 0. && pm.B[i] < fracTrace * tot ) { trace[(size_t)i] = 1; nTrace++; }
    }
    if( !nTrace ) { putBackTotals(); return false; }

    // The part of each species' potential that does not depend on its own amount: F_j = C_j + ln x_j (as in
    // PrimalChemicalPotentials()). kind: 1 = species of a present mixed phase, 2 = pure phase, 0 = not handled.
    std::vector<double> C( (size_t)L, 0. );
    std::vector<char> kind( (size_t)L, 0 );
    std::vector<long int> phOf( (size_t)L, -1 );
    // A dissolved species that the input switches off (upper limit 0) keeps its amount; it is never solved for.
    auto heldOut = [&]( long int j ) { return pm.DUL && pm.DUL[j] <= 0. && kind[(size_t)j] != 2; };
    // The fixed term taken from the solver's potential (non-aqueous species) is read once, before any amount moves.
    std::vector<double> cFromF( (size_t)L, std::numeric_limits<double>::quiet_NaN() );
    auto phaseTerms = [&]() {
    std::fill( kind.begin(), kind.end(), 0 );
    for( long int k = 0, jb = 0; k < pm.FI; jb += pm.L1[k], k++ )
    {
        const long int je = jb + pm.L1[k];
        for( long int j = jb; j < je; j++ ) phOf[(size_t)j] = k;
        if( pm.L1[k] == 1 )
        {   if( pm.PHC[k] != PH_AQUEL && pm.PHC[k] != PH_GASMIX ) { C[(size_t)jb] = pm.G0[jb] + pm.fDQF[jb]; kind[(size_t)jb] = 2; }
            continue; }
        const double XF = pm.XF[k];
        if( !( XF > pm.DSM ) ) continue;
        const double XFA = ( pm.FIs && k < pm.FIs ) ? pm.XFA[k] : 0.;
        const bool carrier = ( pm.PHC[k] == PH_AQUEL && XFA >= pm.XwMinM )
                          || ( ( pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL ) && XFA >= pm.ScMinM );
        if( pm.PHC[k] == PH_AQUEL && !carrier ) continue;
        const double logXw = carrier ? log( XFA ) : 0.;
        double nonLog = 0.;
        if( carrier && AqNonLogTerm( k ) ) nonLog = 1. - XFA / XF;
        for( long int j = jb; j < je; j++ )
        {
            // F = G + ln x - ln Xw + nonLog (or - ln XF); for a present species take C from F itself.
            const double Gj = pm.G0[j] + pm.fDQF[j] + pm.lnGmM[j] + pm.lnGam[j];
            if( pm.DCCW[j] == DC_ASYM_SPECIES && carrier ) { C[(size_t)j] = Gj - logXw + nonLog; kind[(size_t)j] = 1; }
            else if( pm.DCCW[j] == DC_SYMMETRIC ) { C[(size_t)j] = Gj - log( XF ); kind[(size_t)j] = 1; }
            // Outside the aqueous phase the activity term can hold more (surface terms): take it from the solver's own
            // potential of a present species.
            if( kind[(size_t)j] == 1 && pm.PHC[k] != PH_AQUEL )
            {
                if( std::isnan( cFromF[(size_t)j] ) && pm.X[j] > std::min( pm.DcMinM, pm.lowPosNum ) && pm.F[j] != 0. )
                    cFromF[(size_t)j] = pm.F[j] - log( pm.X[j] );
                if( !std::isnan( cFromF[(size_t)j] ) ) C[(size_t)j] = cFromF[(size_t)j];
            }
            if( heldOut( j ) ) kind[(size_t)j] = 0;
        }
    }
    };
    phaseTerms();
    // Which trace elements can be solved this way.
    std::vector<char> ok( (size_t)N, 0 );
    std::vector<char> ignored( (size_t)L, 0 );   // absent solids of two trace elements, far from saturation
    auto mu0 = [&]( long int j ) { double s = 0.; for( long int l = 0; l < N; l++ ) s += pm.U[l] * pm.A[l + j*N]; return s; };
    std::vector<double> phTrace( (size_t)pm.FI, 0. );
    for( long int i = 0; i < N; i++ )
    {
        if( !trace[(size_t)i] ) continue;
        bool good = true;
        for( long int j = 0; j < L && good; j++ )
        {
            const double a = pm.A[i + j*N];
            if( a == 0. || heldOut( j ) ) continue;
            const bool limited = ( pm.DUL && pm.DUL[j] < 1e6 && pm.DUL[j] > 0. ) || ( pm.DLL && pm.DLL[j] > 0. );
            if( kind[(size_t)j] == 1 )
            {   if( limited || !( a > 0. ) ) good = false; else phTrace[(size_t)phOf[(size_t)j]] += pm.X[j]; }
            else if( kind[(size_t)j] == 2 )
            {
                if( limited || !( a > 0. ) ) good = false;
                bool two = false;   // a solid of two trace elements
                for( long int l = 0; l < N; l++ )
                    if( l != i && trace[(size_t)l] && pm.A[l + j*N] != 0. ) two = true;
                if( pm.DUL && pm.DUL[j] <= 0. ) ignored[(size_t)j] = 2;   // suppressed by the input: never forms
                else if( two )
                {   if( pm.X[j] > 0. || mu0( j ) - C[(size_t)j] > -0.5 ) good = false;   // present or near saturation
                    else ignored[(size_t)j] = 1; }
            }
            else if( pm.X[j] > 0. && phOf[(size_t)j] >= 0 && pm.L1[phOf[(size_t)j]] > 1 && pm.XF[phOf[(size_t)j]] > pm.DSM )
                good = false;   // a species of a present phase that this cannot handle (e.g. the solvent)
        }
        ok[(size_t)i] = good;
    }
    for( long int k = 0; k < pm.FI; k++ )   // the phase must stay dilute in the trace species
        if( phTrace[(size_t)k] > 0.05 * pm.XF[k] )
            for( long int i = 0; i < N; i++ ) if( ok[(size_t)i] )
                for( long int j = 0; j < L; j++ )
                    if( phOf[(size_t)j] == k && pm.A[i + j*N] != 0. ) { ok[(size_t)i] = 0; break; }
    long int nOk = 0;
    for( long int i = 0; i < N; i++ ) nOk += ok[(size_t)i];
    if( !nOk ) { putBackTotals(); return false; }

    // A dry first sweep: if no polished element's potential or amounts would change, the polish would end with "nothing moved"
    // and put the exact state back; return at once, without the copy of the whole state.
    {
        auto muD = [&]( long int j ) { double sm = 0.; for( long int l = 0; l < N; l++ ) sm += pm.U[l] * pm.A[l + j*N]; return sm; };
        bool change = false;
        for( long int i = 0; i < N && !change; i++ )
        {
            if( !ok[(size_t)i] ) continue;
            const double ui = pm.U[i];
            std::vector<long int> S, P;
            double fixedB = 0.;
            for( long int j = 0; j < L; j++ )
            {
                const double a = pm.A[i + j*N];
                if( a == 0. ) continue;
                if( kind[(size_t)j] == 1 ) S.push_back( j );
                else if( kind[(size_t)j] == 2 && ignored[(size_t)j] ) continue;
                else if( kind[(size_t)j] == 2 && !( pm.DUL && pm.DUL[j] <= 0. ) ) P.push_back( j );
                else fixedB += a * pm.X[j];
            }
            const double T = pm.B[i] - fixedB;
            if( !( T > 0. ) ) continue;
            std::vector<double> base( S.size() );
            for( size_t q = 0; q < S.size(); q++ ) { const long int j = S[q]; base[q] = muD( j ) - pm.A[i + j*N] * ui - C[(size_t)j]; }
            auto g = [&]( double u, double* dg ) {
                double sm = 0., d = 0.;
                for( size_t q = 0; q < S.size(); q++ )
                {   const double a = pm.A[i + S[q]*N], x = exp( std::min( base[q] + a * u, 700. ) ); sm += a * x; d += a * a * x; }
                if( dg ) *dg = d;
                return sm; };
            double uCap = 1e300; long int pCap = -1;
            for( long int pp : P )
            {   const double a = pm.A[i + pp*N];
                const double cap = ( C[(size_t)pp] - ( muD( pp ) - a * ui ) ) / a;
                if( cap < uCap ) { uCap = cap; pCap = pp; } }
            double u = ui, y = 0.;
            if( S.empty() )
            {   if( pCap < 0 ) continue; u = uCap; y = T / pm.A[i + pCap*N]; }
            else
            {
                for( int it = 0; it < 100; it++ )
                {   double dg; const double gv = g( u, &dg );
                    if( !( gv > 0. ) || !( dg > 0. ) ) { u += 5.; continue; }
                    double du = ( log( T ) - log( gv ) ) * gv / dg;
                    du = std::max( -5., std::min( 5., du ) );
                    u += du;
                    if( fabs( du ) < 1e-13 * std::max( 1., fabs( u ) ) ) break; }
                if( pCap >= 0 && u > uCap )
                {   u = uCap; y = std::max( 0., ( T - g( uCap, nullptr ) ) / pm.A[i + pCap*N] ); }
            }
            if( fabs( u - ui ) >= 1e-12 ) { change = true; break; }
            double moved = 0.;
            for( size_t q = 0; q < S.size(); q++ )
                moved += fabs( pm.A[i + S[q]*N] * ( exp( std::min( base[q] + pm.A[i + S[q]*N] * u, 700. ) ) - pm.X[S[q]] ) );
            for( long int pp : P ) moved += fabs( pm.A[i + pp*N] * ( ( pp == pCap ? y : 0. ) - pm.X[pp] ) );
            if( moved > 1e-9 * pm.B[i] ) change = true;
        }
        if( !change )
        {
            native_trace_decide( "tracepolish-dry ics=%ld nothing=1", nOk );
            putBackTotals();
            return false;
        }
    }
    // An exact copy, to put everything back if the result is not better.
    std::unique_ptr<TMultiBase> saved( new TMultiBase( node1 ) );
    saved->set_def();
    saved->copyMULTI( *this );
    long int i1, i2; double mbBefore, a1;
    native_trace_mb_of( pm, pm.X, i1, mbBefore, i2, a1 );
    const std::vector<double> x0( pm.X, pm.X + L ), u0( pm.U, pm.U + N );

    auto mu = [&]( long int j ) { double s = 0.; for( long int l = 0; l < N; l++ ) s += pm.U[l] * pm.A[l + j*N]; return s; };
    double maxDu = 0.;
    long int sweep = 0, outer = 0;
    for( ; outer < 5; outer++ )
    {
    if( outer > 0 )
    {   TotalPhasesAmounts( pm.X, pm.XF, pm.XFA ); phaseTerms(); }
    double maxDuOuter = 0.;
    for( sweep = 0; sweep < 100; sweep++ )
    {
        maxDu = 0.;
        for( long int i = 0; i < N; i++ )
        {
            if( !ok[(size_t)i] ) continue;
            const double ui = pm.U[i];
            std::vector<long int> S, P;
            double fixedB = 0.;
            for( long int j = 0; j < L; j++ )
            {
                const double a = pm.A[i + j*N];
                if( a == 0. ) continue;
                if( kind[(size_t)j] == 1 ) S.push_back( j );
                else if( kind[(size_t)j] == 2 && ignored[(size_t)j] ) continue;
                else if( kind[(size_t)j] == 2 && !( pm.DUL && pm.DUL[j] <= 0. ) ) P.push_back( j );
                else fixedB += a * pm.X[j];
            }
            const double T = pm.B[i] - fixedB;
            if( !( T > 0. ) ) continue;
            std::vector<double> base( S.size() );
            for( size_t q = 0; q < S.size(); q++ )
            {   const long int j = S[q]; base[q] = mu( j ) - pm.A[i + j*N] * ui - C[(size_t)j]; }
            auto g = [&]( double u, double* dg ) {
                double s = 0., d = 0.;
                for( size_t q = 0; q < S.size(); q++ )
                {   const double a = pm.A[i + S[q]*N], x = exp( std::min( base[q] + a * u, 700. ) ); s += a * x; d += a * a * x; }
                if( dg ) *dg = d;
                return s; };
            double uCap = 1e300; long int pCap = -1;
            for( long int p : P )
            {   const double a = pm.A[i + p*N];
                const double cap = ( C[(size_t)p] - ( mu( p ) - a * ui ) ) / a;
                if( cap < uCap ) { uCap = cap; pCap = p; } }
            double u = ui, y = 0.;
            if( S.empty() )
            {   if( pCap < 0 ) continue; u = uCap; y = T / pm.A[i + pCap*N]; }
            else
            {
                for( int it = 0; it < 100; it++ )   // Newton on ln g(u) = ln T; g is increasing in u
                {   double dg; const double gv = g( u, &dg );
                    if( !( gv > 0. ) || !( dg > 0. ) ) { u += 5.; continue; }
                    double du = ( log( T ) - log( gv ) ) * gv / dg;
                    du = std::max( -5., std::min( 5., du ) );
                    u += du;
                    if( fabs( du ) < 1e-13 * std::max( 1., fabs( u ) ) ) break; }
                if( pCap >= 0 && u > uCap )
                {   u = uCap; y = std::max( 0., ( T - g( uCap, nullptr ) ) / pm.A[i + pCap*N] ); }
            }
            maxDu = std::max( maxDu, fabs( u - ui ) );
            pm.U[i] = u;
            for( size_t q = 0; q < S.size(); q++ )
                pm.X[S[q]] = exp( std::min( base[q] + pm.A[i + S[q]*N] * u, 700. ) );
            for( long int p : P ) pm.X[p] = ( p == pCap ) ? y : 0.;
        }
        maxDuOuter = std::max( maxDuOuter, maxDu );
        if( maxDu < 1e-12 ) break;
    }
    if( maxDuOuter < 1e-10 ) break;
    }
    // A species that the solver had left at zero stays at zero unless it now holds a real share of a trace element;
    // otherwise the next warm start would begin with many more species to carry.
    for( long int j = 0; j < L; j++ )
    {
        if( kind[(size_t)j] != 1 || x0[(size_t)j] != 0. || pm.X[j] == 0. ) continue;
        bool keep = false;
        for( long int i = 0; i < N && !keep; i++ )
            if( ok[(size_t)i] && pm.A[i + j*N] > 0. && pm.A[i + j*N] * pm.X[j] > 1e-6 * pm.B[i] ) keep = true;
        if( !keep ) pm.X[j] = 0.;
    }
    // Close each trace balance exactly (its tolerance is pa_DHB times its own small amount): the remainder goes to the
    // saturated solid, or else the element's species are scaled.
    for( int rep = 0; rep < 3; rep++ )
        for( long int i = 0; i < N; i++ )
        {
            if( !ok[(size_t)i] ) continue;
            double sumS = 0., other = 0.; long int pSat = -1;
            for( long int j = 0; j < L; j++ )
            {   const double a = pm.A[i + j*N];
                if( a == 0. || pm.X[j] == 0. ) continue;
                if( kind[(size_t)j] == 1 ) sumS += a * pm.X[j];
                else if( kind[(size_t)j] == 2 && pSat < 0 ) { pSat = j; other += a * pm.X[j]; }
                else other += a * pm.X[j]; }
            const double rest = pm.B[i] - sumS - other;
            if( pSat >= 0 && pm.X[pSat] + rest / pm.A[i + pSat*N] >= 0. ) pm.X[pSat] += rest / pm.A[i + pSat*N];
            else if( sumS > 0. )
            {   const double f = ( pm.B[i] - other ) / sumS;
                if( f > 0. ) for( long int j = 0; j < L; j++ )
                    if( kind[(size_t)j] == 1 && pm.A[i + j*N] != 0. ) pm.X[j] *= f; }
        }
    // An ignored solid must still be undersaturated.
    bool ignoredOk = true;
    for( long int j = 0; j < L; j++ ) if( ignored[(size_t)j] == 1 && mu( j ) - C[(size_t)j] > 1e-6 )
    {   ignoredOk = false;
        native_trace_decide( "tracepolish-ignored-supersat solid=%s si=%.3e", trace_safe_name( char_array_to_string( pm.SM[j], MAXDCNAME ) ).c_str(), mu( j ) - C[(size_t)j] ); }
    // Energy change of the moved trace species at fixed phase terms, with the change of the other balances valued at
    // their potentials: f(x) = x (C + ln x - 1) for a species of a mixed phase, x C for a pure phase.
    double dGpolish = 0.;
    for( long int j = 0; j < L; j++ )
    {
        if( pm.X[j] == x0[(size_t)j] || !kind[(size_t)j] ) continue;
        auto f = [&]( double x ) { return kind[(size_t)j] == 2 ? x * C[(size_t)j]
                                         : ( x > 0. ? x * ( C[(size_t)j] + log( x ) - 1. ) : 0. ); };
        double db = 0.;
        for( long int i = 0; i < N; i++ ) if( !ok[(size_t)i] ) db += u0[(size_t)i] * pm.A[i + j*N];
        dGpolish += f( pm.X[j] ) - f( x0[(size_t)j] ) - db * ( pm.X[j] - x0[(size_t)j] );
    }
    // Correct the major balances, which the trace species changed slightly.
    for( int pass = 0; pass < 3; pass++ )
    {
        std::vector<double> r( (size_t)N ), d( (size_t)L, 0. );
        for( long int i = 0; i < N; i++ ) r[(size_t)i] = pm.B[i];
        for( long int j = 0; j < L; j++ ) if( pm.X[j] != 0. ) for( long int i = 0; i < N; i++ ) r[(size_t)i] -= pm.A[i + j*N] * pm.X[j];
        for( long int i = 0; i < N; i++ ) if( ok[(size_t)i] ) r[(size_t)i] = 0.;
        long int b1, b2; double before, b3; native_trace_mb_of( pm, pm.X, b1, before, b2, b3 );
        if( !( before > 1e-3 ) ) break;
        if( !balance_correction_qr( pm, pm.X, N, r, d, -1, false ) ) break;
        const double sf = balance_correction_step( pm, pm.X, d );
        if( !( sf > 0. ) ) break;
        std::vector<double> keep( pm.X, pm.X + L );
        for( long int j = 0; j < L; j++ ) pm.X[j] += sf * d[(size_t)j];
        long int c1, c2; double after, c3; native_trace_mb_of( pm, pm.X, c1, after, c2, c3 );
        if( !( after < before ) ) { std::copy( keep.begin(), keep.end(), pm.X ); break; }
    }
    TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
    // The phase terms were taken from the phases as they were; the result is valid only if each phase is still dilute
    // in the moved trace species.
    bool diluteOk = true;
    {   std::vector<double> phNow( (size_t)pm.FI, 0. );
        for( long int j = 0; j < L; j++ )
        {   if( kind[(size_t)j] != 1 || phOf[(size_t)j] < 0 ) continue;
            for( long int i = 0; i < N; i++ )
                if( ok[(size_t)i] && pm.A[i + j*N] != 0. ) { phNow[(size_t)phOf[(size_t)j]] += pm.X[j]; break; } }
        for( long int k = 0; k < pm.FI && diluteOk; k++ )
            if( phNow[(size_t)k] > 0.05 * pm.XF[k] )
            {   diluteOk = false;
                native_trace_decide( "tracepolish-notdilute phase=%s share=%.3e", trace_safe_name( char_array_to_string( pm.SF[k], MAXPHNAME ) ).c_str(),
                                     pm.XF[k] > 0. ? phNow[(size_t)k] / pm.XF[k] : 1. ); } }
    long int j1, j2; double mbAfter, a2;
    native_trace_mb_of( pm, pm.X, j1, mbAfter, j2, a2 );
    const bool accept = ignoredOk && diluteOk && dGpolish <= 1e-12 * std::max( 1., fabs( pm.FX ) ) && mbAfter <= std::max( mbBefore, 1. );
    native_trace_decide( "tracepolish-worst ic=%s polished=%d", j1 >= 0 ? trace_safe_name( char_array_to_string( pm.SB[j1], MAXICNAME ) ).c_str() : "-", j1 >= 0 ? (int)ok[(size_t)j1] : -1 );
    native_trace_decide( "tracepolish ics=%ld outer=%ld sweeps=%ld maxdu=%.3e dG=%.3e mbbefore=%.3e mbafter=%.3e ok=%d",
                         nOk, outer, sweep, maxDu, dGpolish, mbBefore, mbAfter, accept ? 1 : 0 );
    if( !accept )
    {
        copyMULTIData( *saved, false );
        putBackTotals();
        return false;
    }
    ipm_logger->debug( "Trace polish: {} trace elements solved again, G changed by {:.3g} RT", nOk, dGpolish );
    // Nothing moved: put back the exact state, so the result is the same as without the polish.
    double maxDx = 0.;   // largest share of a polished element's bulk that moved
    for( long int i = 0; i < N; i++ )
    {
        if( !ok[(size_t)i] ) continue;
        double moved = 0.;
        for( long int j = 0; j < L; j++ ) moved += fabs( pm.A[i + j*N] * ( pm.X[j] - x0[(size_t)j] ) );
        maxDx = std::max( maxDx, moved / pm.B[i] );
    }
    if( !( maxDx > 1e-9 ) )
    {
        copyMULTIData( *saved, false );
        putBackTotals();
        return false;
    }
    // Update only the values of the moved species and of the polished elements; the rest stays as the solver left it.
    const double ln10 = log( 10. );
    double ymPerX = 0.;   // molality per mole in the aqueous phase, from an unmoved solute
    for( long int j = 0; j < L && ymPerX == 0.; j++ )
        if( phOf[(size_t)j] == 0 && pm.PHC[0] == PH_AQUEL && j != pm.LO && pm.X[j] == x0[(size_t)j] && pm.X[j] > 0. && pm.Y_m && pm.Y_m[j] > 0. )
            ymPerX = pm.Y_m[j] / pm.X[j];
    for( long int j = 0; j < L; j++ )
    {
        bool moved = pm.X[j] != x0[(size_t)j];
        double dmu = 0.;
        for( long int i = 0; i < N; i++ ) if( pm.A[i + j*N] != 0. && pm.U[i] != u0[(size_t)i] ) { dmu += pm.A[i + j*N] * ( pm.U[i] - u0[(size_t)i] ); moved = true; }
        if( !moved ) continue;
        pm.Y[j] = pm.X[j];
        if( pm.Y_la ) pm.Y_la[j] += dmu / ln10;
        if( pm.Y_m )
        {   if( x0[(size_t)j] > 0. ) pm.Y_m[j] *= pm.X[j] / x0[(size_t)j];
            else if( phOf[(size_t)j] == 0 ) pm.Y_m[j] = pm.X[j] * ymPerX; }
        if( kind[(size_t)j] == 1 && pm.X[j] > 0. ) pm.F[j] = C[(size_t)j] + log( pm.X[j] );
        if( kind[(size_t)j] == 2 )
        {   const long int k = phOf[(size_t)j];
            pm.Falp[k] = ( mu( j ) - C[(size_t)j] ) / ln10;
            pm.F[j] = C[(size_t)j]; }
    }
    TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
    // Phase bulk, volume, mass and element molalities follow the new amounts.
    CalculateConcentrations( pm.X, pm.XF, pm.XFA );
    pm.FX += dGpolish;
    return true;
}

void TMultiBase::ActivityConsistencyCheck()
{
    // A species whose activity term was still being smoothed when the IPM loop stopped is not at equilibrium:
    // its molality times activity coefficient and its activity from the element potentials then differ.
    // Such species are usually trace species, so the loop's stopping test does not see them.
    if( pm.MK || pm.PZ || pm.FI < 1 || pm.PHC[0] != PH_AQUEL || !pm.Y_m || !pm.Gamma || !pm.Y_la || !pm.L1
        || !( pm.XF[0] > pm.DSM ) )
        return;
    const double tol = 0.01;      // in log10 units
    const double mMin = 1e-13;    // molality below which a species is not checked
    long int nFound = 0, jWorst = -1;
    double worst = 0.;
    std::vector<long int> counted;   // every species that differs by more than tol
    std::vector<double> gainOf;      // most G could drop if that species alone moved to its equilibrium amount
    for( long int j = 0; j < pm.L1[0] && j < pm.L; j++ )
    {
        if( j == pm.LO || pm.DCC[j] == DC_AQ_SOLVENT || pm.DCC[j] == DC_AQ_SOLVCOM || pm.DCC[j] == DC_AQ_ELECTRON || !( pm.X[j] > 0. ) || !( pm.Y_m[j] > mMin ) || !( pm.Gamma[j] > 0. ) )
            continue;
        if( pm.DUL && pm.DUL[j] < 1e6 && pm.X[j] >= pm.DUL[j] * ( 1. - 1e-9 ) ) continue;   // held at its upper limit
        if( pm.DLL && pm.DLL[j] > 0. && pm.X[j] <= pm.DLL[j] * ( 1. + 1e-9 ) ) continue;    // held at its lower limit
        const double dev = fabs( log10( pm.Y_m[j] * pm.Gamma[j] ) - pm.Y_la[j] );
        if( !( dev > tol ) ) continue;
        nFound++;
        counted.push_back( j );
        // Its chemical potential is off by s = dev ln 10; moving its amount by a factor exp(s) gains about x (exp(s) - 1 - s).
        const double sj = dev * log( 10. );
        gainOf.push_back( pm.X[j] * ( exp( sj ) - 1. - sj ) );
        if( dev > worst ) { worst = dev; jWorst = j; }
    }
    if( nFound == 0 )
        return;
    const std::string name = trace_safe_name( char_array_to_string( pm.SM[jWorst], MAXDCNAME ) );
    native_trace_decide( "actconsist species=%ld worst=%.3e name=%s tol=%.1e", (long)nFound, worst, name.c_str(), tol );
    // When nothing in the bulk fixes the redox level, the energy does not fix the activity of a species such as H2 or O2.
    // Only the text changes: the Optima finish still runs.
    bool redoxNote = false;    // the worst species is not determined by the energy
    bool anyFixed = true;      // some species that differs is determined by the energy
    double gainFixed = 0.;     // sum of gainOf over the species determined by the energy
    for( double g : gainOf ) gainFixed += g;
#ifdef USE_OPTIMA_SOLVER
    if( optima_control_conditions.empty() )
    {
        const RedoxFreeCheck rf = CheckRedoxFree();
        anyFixed = false;
        gainFixed = 0.;
        for( size_t n = 0; n < counted.size(); n++ )
        {
            const long int j = counted[n];
            const double e = RedoxShift( rf, j );
            const bool free = !std::isnan( e ) && fabs( e ) > 1e-6;
            if( j == jWorst && free )
            {
                redoxNote = true;
                native_trace_decide( "actconsist-redoxfree name=%s shift=%g", name.c_str(), e );
            }
            if( !free ) { anyFixed = true; gainFixed += gainOf[n]; }
        }
    }
#endif
    // The Optima finish keeps its answer only when G drops by more than 1e-8, so a smaller possible gain cannot change the answer.
    const double gainMin = 1e-8;
    native_trace_decide( "actconsist-gain fixed=%d gain=%.3e min=%.1e", anyFixed ? 1 : 0, gainFixed, gainMin );
    if( anyFixed && !( gainFixed > gainMin ) )
        anyFixed = false;
    const std::string more = nFound > 1 ? fmt::format( " ({} dissolved species differ by more than {})", nFound, tol ) : std::string();
    const std::string note = redoxNote
        ? fmt::format( "The activity of {} differs from its molality times activity coefficient by {:.2g} in log10{}. "
                       "Nothing in the input fixes the redox level, so the activity of {} is not determined. "
                       "Set an Eh target or add a redox buffer.", name, worst, more, name )
        : fmt::format( "The activity of {} differs from its molality times activity coefficient by {:.2g} in log10{}, "
                       "so the result may stop short of equilibrium. Try HOP or AOP for this system.", name, worst, more );
    trace_growth_note = trace_growth_stuck ? trace_growth_note + " " + note : note;
    activity_mismatch = true;
    // When every species that differs is set only by an undetermined redox level, the energy cannot rank two answers,
    // so the Optima finish cannot improve this one: only the warning is given. The same holds when G can drop only a little.
    if( anyFixed )
        trace_growth_stuck = true;
#ifdef USE_OPTIMA_SOLVER
    // The Optima finish reports instead; it does not run when a pH or Eh target is set.
    if( trace_growth_stuck && base_param()->NativeOptimaFinish > 0 && ( optima_control_conditions.empty() || native_finish_ignores_target( base_param() ) ) ) return;
#endif
    gems_logger->log( first_note_for_system( char_array_to_string( pm.stkey, EQ_RKLEN ).c_str(), "actconsist" )
                          ? spdlog::level::warn : spdlog::level::debug, "{}", note );
}

void TMultiBase::TraceGrowthCheck()
{
    const long int N = pm.N, L = pm.L;
    if( N < 1 || L < 1 || !pm.A || !pm.X || !pm.U || !pm.F || !pm.L1 || !pm.XF || !pm.PHC ) return;
    const double tol = base_param()->GAS;
    if( !( tol > 0. ) ) return;
    double total = 0.;
    for( long int j = 0; j < L; j++ )
        if( pm.X[j] > 0. ) total += pm.X[j];
    // "Trace": so little that the stop test, which weighs each species with its amount, does not see that the phase grows.
    const double traceAmount = 1e-4 * total;
    long int nFound = 0; double worst = 0.; long int kWorst = -1;
    std::string listed;
    for( long int k = 0, jb = 0; k < pm.FI; jb += pm.L1[k], k++ )
    {
        const char ph = pm.PHC[k];
        if( ph == PH_AQUEL || ph == PH_GASMIX || ph == PH_FLUID || ph == PH_PLASMA ) continue;
        const bool absentSolid = pm.L1[k] == 1 && !( pm.XF[k] > pm.DSM ) && jb < L
                                 && !( pm.DUL && pm.DUL[jb] <= 0. );   // not held out by the input
        if( !absentSolid && ( !( pm.XF[k] > pm.DSM ) || !( pm.XF[k] < traceAmount ) ) ) continue;
        double pull = 0., gain = 0.;
        for( long int j = jb; j < jb + pm.L1[k] && j < L; j++ )
        {
            if( !absentSolid && !( pm.X[j] > 0. ) ) continue;
            if( pm.DUL && pm.DUL[j] < 1e6 && pm.X[j] >= pm.DUL[j] * ( 1. - 1e-9 ) ) continue;  // held at its upper limit
            double s = absentSolid ? pm.G0[j] + ( pm.fDQF ? pm.fDQF[j] : 0. ) : pm.F[j];
            for( long int i = 0; i < N; i++ ) s -= pm.U[i] * pm.A[i + j*N];
            if( !( -s > tol ) ) continue;         // the species tends to grow
            double room = 1e300;                  // most it could grow: limited by its scarcest element
            for( long int i = 0; i < N; i++ )
            {
                const double a = pm.A[i + j*N];
                if( a > 0. && ( !pm.ICC || ( pm.ICC[i] != IC_CHARGE && pm.ICC[i] != IC_VOLUME ) ) )
                    room = std::min( room, fabs( pm.B[i] ) / a );
            }
            pull = std::max( pull, -s );
            if( room < 1e300 ) gain = std::max( gain, 0.5 * ( -s ) * room );   // rough energy that could be gained
        }
        // Only when the possible gain matters next to the whole system's energy; a trace mineral of a
        // scarce element cannot change the answer even if it tends to grow.
        if( !( pull > tol ) || !( gain > 1e-8 * fabs( pm.FX ) ) ) continue;
        const std::string name = trace_safe_name( char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) );
        if( nFound++ < 8 ) listed += ( listed.empty() ? "" : ", " ) + name;
        if( gain > worst ) { worst = gain; kWorst = k; }
    }
    // A dissolved species at exactly zero whose potentials ask for a very large amount: it was removed and cannot
    // come back by itself. For O2 or H2 the redox level then runs away and can shift the solids.
    long int nZeroed = 0, jZeroed = -1; double worstZeroed = 10.;   // ln of the mole fraction; above any activity term
    // The phase cleanup has met such a species in this call, or the scan is not needed. Not for a trace of water.
    if( zeroedAsksMore_ && pm.PHC[0] == PH_AQUEL && pm.XF[0] > 1e-6 * total )
        for( long int j = 0; j < pm.L1[0] && j < L; j++ )
        {
            if( pm.X[j] > 0. || ( pm.DUL && pm.DUL[j] <= 0. ) || pm.DCC[j] == DC_AQ_ELECTRON ) continue;
            double s = pm.G0[j] + ( pm.fDQF ? pm.fDQF[j] : 0. );
            bool canForm = true;                  // all its elements are in the system
            for( long int i = 0; i < N; i++ )
            {
                const double a = pm.A[i + j*N];
                s -= pm.U[i] * a;
                if( a > 0. && ( !pm.ICC || ( pm.ICC[i] != IC_CHARGE && pm.ICC[i] != IC_VOLUME ) ) && !( pm.B[i] > 0. ) ) canForm = false;
            }
            if( !canForm || !( -s > 10. ) ) continue;
            nZeroed++;
            if( -s > worstZeroed ) { worstZeroed = -s; jZeroed = j; }
        }
    zeroedAsksMore_ = nZeroed > 0;   // from here: such a species is in the answer
    if( nFound == 0 && nZeroed == 0 ) return;
    trace_growth_stuck = true;
    if( nZeroed > 0 )
        native_trace_decide( "zeroedgrowth species=%ld worst=%s lnx=%.3e", (long)nZeroed,
                             trace_safe_name( char_array_to_string( pm.SM[jZeroed], MAXDCNAME ) ).c_str(), worstZeroed );
    if( nFound == 0 )
        trace_growth_note = fmt::format( "The dissolved species {} was removed but still tends to form, so the result may stop short of "
                           "equilibrium. Try HOP or AOP for this system.",
                           trace_safe_name( char_array_to_string( pm.SM[jZeroed], MAXDCNAME ) ) );
    else
    {
        trace_growth_note = fmt::format( "{} is absent or only in a trace amount but still tends to form, so the result may stop short of "
                           "equilibrium{}. Try HOP or AOP for this system.",
                           trace_safe_name( char_array_to_string( pm.SF[kWorst] + MAXSYMB, MAXPHNAME ) ),
                           nFound > 1 ? fmt::format( " ({} such phases: {})", nFound, listed ) : std::string() );
        native_trace_decide( "tracegrowth phases=%ld worstgain=%.3e tol=%.1e list=%s", (long)nFound, worst, tol, listed.c_str() );
    }
#ifdef USE_OPTIMA_SOLVER
    // The Optima finish reports instead; it does not run when a pH or Eh target is set.
    if( base_param()->NativeOptimaFinish > 0 && ( optima_control_conditions.empty() || native_finish_ignores_target( base_param() ) ) ) return;
#endif
    gems_logger->log( first_note_for_system( char_array_to_string( pm.stkey, EQ_RKLEN ).c_str(), "tracegrowth" )
                          ? spdlog::level::warn : spdlog::level::debug, "{}", trace_growth_note );
}

// StrandedElementCheck: an element that can only live in one multi-component phase and holds
// that phase open (e.g. trace elements whose only carriers are aqueous, in a system with very
// little water). Read-only, on the converged answer: IC i (not charge/volume, B[i] > 0) whose
// carriers - species with a(i,j) != 0 not excluded by DUL = 0 - all belong to one
// multi-component phase k. Then
//   share_i = sum_{carriers in k} X[j] / XF[k]    (fraction of phase k's moles that carry i)
//   trace_k = XF[k] / sum_k XF[k]                 (phase k's size relative to the system)
// Warn when share_i >= kStrandedShareWarn and trace_k <= kStrandedTraceWarn.
// GEMS3K_STRANDED_PROBE prints every confined element with both numbers. An element held only
// by pure phases is not flagged. The remedy is a host phase or removing the element.
void TMultiBase::StrandedElementCheck()
{
    const long int N = pm.N, L = pm.L, FI = pm.FI;
    if( N < 1 || L < 1 || FI < 1 || !pm.A || !pm.X || !pm.XF || !pm.L1 || !pm.B ) return;
    const bool probe = getenv( "GEMS3K_STRANDED_PROBE" ) != nullptr;
    static const double kStrandedShareWarn = 1e-2, kStrandedTraceWarn = 1e-6;

    std::vector<long int> phaseOf( (size_t)L, -1 );
    for( long int k = 0, jb = 0; k < FI; jb += pm.L1[k], k++ )
        for( long int j = jb; j < jb + pm.L1[k] && j < L; j++ ) phaseOf[(size_t)j] = k;
    double total = 0.;
    for( long int k = 0; k < FI; k++ ) if( pm.XF[k] > 0. ) total += pm.XF[k];
    if( !( total > 0. ) ) return;

    auto trimmed = []( std::string s ) { s.erase( s.find_last_not_of( " \t" ) + 1 ); return s; };
    std::string report;
    long int nWarn = 0;
    for( long int i = 0; i < N; i++ )
    {
        if( !( pm.B[i] > 0. ) ) continue;
        if( pm.ICC && ( pm.ICC[i] == IC_CHARGE || pm.ICC[i] == IC_VOLUME ) ) continue;
        long int k = -1; bool confined = true; double carried = 0.;
        for( long int j = 0; j < L && confined; j++ )
        {
            if( pm.A[i + j*N] == 0. ) continue;
            if( pm.DUL && pm.DUL[j] < 1e6 && !( pm.DUL[j] > 0. ) ) continue;    // excluded species
            const long int kj = phaseOf[(size_t)j];
            if( k < 0 ) k = kj; else if( kj != k ) confined = false;
            if( pm.X[j] > 0. ) carried += pm.X[j];
        }
        if( !confined || k < 0 || pm.L1[k] < 2 ) continue;
        const double nk = pm.XF[k] > 0. ? pm.XF[k] : 0.;
        const double share = nk > 0. ? carried / nk : 1.;
        const double trace = nk / total;
        // icName is compared against elementsOfInterest, so it stays the trimmed name; only the
        // copy that goes into the DECIDE payload is made separator-safe.
        const std::string icName = trimmed( char_array_to_string( pm.SB[i], MAXICNAME ) );
        const std::string icNameSafe = trace_safe_name( icName );
        const std::string phName = trace_safe_name( char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) );
        if( probe )
            fprintf( stderr, "STRANDPROBE ic=%s phase=%s class=%c b_internal=%.3e phase_mol=%.3e share=%.3e trace=%.3e\n",
                     icName.c_str(), phName.c_str(), pm.PHC ? pm.PHC[k] : '?', pm.B[i],
                     pm.SizeFactor > 0. ? nk / pm.SizeFactor : nk, share, trace );
        if( share >= kStrandedShareWarn && trace <= kStrandedTraceWarn )
        {
            // nk is in pa_DG's internal scale here (GibbsEnergyMinimization runs rescaled); report real moles
            const double nkReal = pm.SizeFactor > 0. ? nk / pm.SizeFactor : nk;
            // with elements marked of interest, name which kind this is: the remedy differs
            std::string tag;
            if( !elementsOfInterest.empty() )
                tag = std::find( elementsOfInterest.begin(), elementsOfInterest.end(), icName ) != elementsOfInterest.end()
                      ? " [of interest]" : " [default seed]";
            report += fmt::format( "{}{} in {} ({:.2g} mol, {:.0f} % of it){}", report.empty() ? "" : "; ",
                                   icNameSafe, phName, nkReal, 100. * share, tag );
            nWarn++;
        }
    }
    if( !nWarn ) return;
    native_trace_decide( "stranded-element n=%ld list=%s", nWarn, report.c_str() );

    static std::mutex warnedMutex;
    static std::set<std::string> warned;
    std::string key;   // element + phase names only: the amounts change along a sweep
    for( size_t a = 0, b; a < report.size(); a = b + 2 )
    {
        b = report.find( "; ", a ); if( b == std::string::npos ) b = report.size();
        const std::string item = report.substr( a, b - a );
        key += item.substr( 0, item.find( " (" ) ) + ";";
    }
    {
        std::lock_guard<std::mutex> lock( warnedMutex );
        if( !warned.insert( key ).second ) return;
    }
    gems_logger->warn(
        "Fragile system: {} element(s) exist only in one solution phase, which is present here only as a "
        "trace made mostly of that element. Results can be lost or change under tiny input changes, and "
        "pH/Eh/ionic strength are not meaningful. Try: add a phase that can host the element, or remove "
        "the element.{} Element in phase: {}", nWarn,
        elementsOfInterest.empty() ? "" : " An element tagged [default seed] is only a placeholder, so "
        "removing it is the direct fix.", report );
}


/// State probe (GEMS3K_STATE_PROBE=<file>): one line per call site with a bitwise hash of each main MULTI array, so two
/// calls on the same input can be compared to find the state that one of them carries over from earlier calls.
static void state_probe( const MULTI& pm, const char* where )
{
    static FILE* fp = []() -> FILE* { const char* f = std::getenv( "GEMS3K_STATE_PROBE" ); return f ? fopen( f, "a" ) : nullptr; }();
    if( !fp ) return;
    auto h = []( const double* a, long int n ) -> unsigned long long {
        unsigned long long x = 1469598103934665603ULL;
        if( !a ) return 0;
        for( long int i = 0; i < n; i++ ) { unsigned long long b; std::memcpy( &b, &a[i], 8 ); x = ( x ^ b ) * 1099511628211ULL; }
        return x; };
    const long int L = pm.L, N = pm.N, FI = pm.FI, FIs = pm.FIs;
    fprintf( fp, "STATE %s pNP=%ld IT=%ld ITaia=%ld K2=%ld", where, (long)pm.pNP, (long)pm.IT, (long)pm.ITaia, (long)pm.K2 );
    struct A { const char* n; const double* a; long int k; } arr[] = {
        {"B",pm.B,N},{"Y",pm.Y,L},{"X",pm.X,L},{"XY",pm.XY,L},{"lnGam",pm.lnGam,L},{"lnGmo",pm.lnGmo,L},{"Gamma",pm.Gamma,L},
        {"GamFs",pm.GamFs,L},{"G0",pm.G0,L},{"G",pm.G,L},{"F0",pm.F0,L},{"F",pm.F,L},{"fDQF",pm.fDQF,L},{"W",pm.W,L},
        {"MU",pm.MU,L},{"EMU",pm.EMU,L},{"NMU",pm.NMU,L},{"Wx",pm.Wx,L},{"DUL",pm.DUL,L},{"DLL",pm.DLL,L},{"U",pm.U,N},
        {"Uefd",pm.Uefd,N},{"XF",pm.XF,FI},{"YF",pm.YF,FI},{"XFA",pm.XFA,FIs},{"Falp",pm.Falp,FI},{"Falps",pm.Falps,FI},
        {"FitVar",pm.FitVar,5},{"Y_la",pm.Y_la,L},{"lnSAC",pm.lnSAC ? &pm.lnSAC[0][0] : nullptr,pm.Lads*4},{"Pparc",pm.Pparc,L} };
    for( const A& x : arr ) fprintf( fp, " %s=%016llx", x.n, h( x.a, x.k ) );
    fprintf( fp, " PCI=%.17g FX=%.17g\n", pm.PCI, pm.FX );
    fflush( fp );
}

void TMultiBase::GibbsEnergyMinimization()
{
  bool IAstatus;
  FindFreePotentials();
  Reset_uDD( 0L, uDDtrace); // Experimental - added 06.05.2011 KD
  smoothPrevD_.clear();      // pa_PhaseSmoothing: each solve starts without a previous step
  smoothPrevIT_ = -1;
  smoothFlips_.clear();     // pa_PhaseSmoothingFlips: the sign flips are counted again in each solve
  pm.CondNum = 0.;     // reset condition-number diagnostics for this GEM call;
  pm.CondNumDiag = 0.;  // updated to the worst case seen across internal linear solves below
  pm.SolveTimeMs = 0.;      // per-phase timing: reset, accumulated across internal linear
  pm.CondNumTimeMs = 0.;    // solves below (SolveTimeMs) and its diagnostics-only subset
  pm.SolveCallCount = 0;    // (CondNumTimeMs); lets per-system overhead be measured directly,
                            // from a single run, instead of differencing two separate builds

  TNode::ipmlog_file->debug(" GEMIPM TC={}", pm.TCc);
  state_probe( pm, "entry" );

  // One CALL header per equilibrium calculation, so a trace file holding several
  // calls can be split, and so the thresholds every later PSSC line is compared
  // against are recorded once rather than repeated per phase.
  if( FILE* ntf = native_trace_file() )
  {
      const BASE_PARAM* pa0 = base_param();
      fprintf( ntf, "CALL  pNP=%ld N=%ld L=%ld Ls=%ld FI=%ld TK=%.4f Pbar=%.6e"
                    " PC=%d DF=%.3e DFM=%.3e PRD=%d DSM=%.3e DcMinM=%.3e DHBM=%.3e"
                    " DT=%d IIM=%d DP=%d\n",
               (long)pm.pNP, (long)pm.N, (long)pm.L, (long)pm.Ls, (long)pm.FI,
               pm.T, pm.P, (int)pa0->PC, pa0->DF, pa0->DFM, (int)pa0->PRD,
               pm.DSM, pm.DcMinM, pm.DHBM, (int)pa0->DT, (int)pa0->IIM, (int)pa0->DP );
      fflush( ntf );
  }

#ifndef NDEBUG
  // DATABR values as received, before any internal processing (debug level), to tell a
  // caller-side problem from a solver-side one.
  if(gems_logger->should_log(spdlog::level::debug)) {
      gems_logger->debug("GibbsEnergyMinimization() entry - bulk composition B[]:");
      for(int i = 0; i < pm.N; i++)
          gems_logger->debug("  B[{}] = {:.6e}", i, pm.B[i]);
      gems_logger->debug("GibbsEnergyMinimization() entry - DC limits DUL[]/DLL[]:");
      for(int j = 0; j < pm.L; j++)
          gems_logger->debug("  j={} DUL={:.6e} DLL={:.6e}", j, pm.DUL[j], pm.DLL[j]);
  }
#endif

FORCED_AIA:
    GEM_IPM_Init();
   if( pm.pNP )
   {
      if( pm.ITaia <=30 )       // Foolproof
           pm.IT = 30;
       else
           pm.IT = pm.ITaia;  // Setting number of iterations for the smoothing parameter
      Set_DC_limits( true );  // Experimental location for setting AMRs 29.07.15
   }

   IAstatus = GEM_IPM_InitialApproximation( );
   state_probe( pm, "afterIA" );
   if( FILE* ntf = native_trace_file() )
   {
       long int nz = 0;
       std::string zeroNames;   // the first species that start at 0, with an upper limit above 0
       for( long int j = 0; j < pm.L; j++ )
           if( pm.Y[j] == 0. )
           {
               nz++;
               if( pm.DUL[j] > 0. && std::count( zeroNames.begin(), zeroNames.end(), ',' ) < 8 )
               {
                   if( !zeroNames.empty() ) zeroNames += ',';
                   std::string nm = char_array_to_string( pm.SM[j], MAXDCNAME );
                   nm.erase( nm.find_last_not_of( ' ' ) + 1 );
                   zeroNames += nm;
               }
           }
       fprintf( ntf, "INIT  pNP=%ld IAstatus=%d zeroDC=%ld of %ld names=%s\n",
                (long)pm.pNP, (int)IAstatus, (long)nz, (long)pm.L, zeroNames.empty() ? "-" : zeroNames.c_str() );
       fflush( ntf );
   }
   // A warm start that has an element of the bulk but no species above 0 to carry it cannot reach a
   // solution (a species at exactly 0 cannot grow), so the call starts cold
   if( pm.pNP && IAstatus == false )
   {
       long int iMiss = -1;
       for( long int i = 0; i < pm.N && iMiss < 0; i++ )
       {
           if( !( pm.B[i] > 0. ) || ( pm.ICC && ( pm.ICC[i] == IC_CHARGE || pm.ICC[i] == IC_VOLUME ) ) )
               continue;
           bool carried = false;
           for( long int j = 0; j < pm.L && !carried; j++ )
               carried = pm.A[ i + j*pm.N ] > 0. && pm.Y[j] > 0.;
           if( !carried )
               iMiss = i;
       }
       if( iMiss >= 0 )
       {
           const std::string ic = char_array_to_string( pm.SB[iMiss], MAXICNAME );
           native_trace_decide( "warmnocarrier ic=%s b=%.6e", ic.c_str(), pm.B[iMiss] );
           ipm_logger->debug( "Warm start: no species carries {} (b = {:g}); the call starts cold", ic, pm.B[iMiss] );
           pm.pNP = 0;
           pm.MK = 0;
           Reset_uDD( 0L, uDDtrace );
           goto FORCED_AIA;
       }
   }
   if( IAstatus == false )
   {
      //Wrapper call for the IPM iteration sequence
      GEM_IPM( -1 );
      if( !pm.pNP )
          pm.ITaia = pm.IT;

       // calculation of demo data for gases
       for( long int ii=0; ii<pm.N; ii++ )
           pm.U_r[ii] = pm.U[ii]*pm.RT;
       GasParcP();  // do we really need it?
   }
   pm.IT = pm.ITG;

   // A species at exactly 0 in a present solution phase cannot grow in a warm solve. If the converged
   // potentials give it an amount that holds more than 1e-6 of an element's bulk, the zero is wrong and
   // the call starts cold. With the same input as the previous solve, a cold start gives the same answer,
   // so the check runs only after the bulk, T, P or a zero upper limit changed.
   if( pm.MK != 2 && pm.pNP && IAstatus == false && pm.FIs > 0 && warmInputChanged_ )
   {
       const double t = 1e-20;   // test amount for the potential of a zero species
       std::vector<double> Yt( pm.Y, pm.Y + pm.L ), Ft( (size_t)pm.L, 0. ), YFt( (size_t)pm.FI, 0. ), YFAt( (size_t)pm.FIs, 0. );
       std::vector<long int> zj;
       for( long int k = 0, jb = 0; k < pm.FIs; jb += pm.L1[k], k++ )
       {
           if( pm.L1[k] < 2 || !( pm.YF[k] > pm.DSM ) )
               continue;
           for( long int j = jb; j < jb + pm.L1[k]; j++ )
               if( pm.Y[j] == 0. && pm.DUL[j] > 0. && pm.DLL[j] <= 0. )
               { Yt[(size_t)j] = t; zj.push_back( j ); }
       }
       if( !zj.empty() )
       {
           TotalPhasesAmounts( Yt.data(), YFt.data(), YFAt.data() );
           PrimalChemicalPotentials( Ft.data(), Yt.data(), YFt.data(), YFAt.data() );
           long int jBad = -1;
           double worst = 0.;
           WarmRedox redox( *this );
           for( long int j : zj )
           {
               double mu = 0.;
               for( long int i = 0; i < pm.N; i++ ) mu += pm.A[ i + j*pm.N ] * pm.U[i];
               const double lnN = std::log( t ) + std::min( mu - Ft[(size_t)j], 700. );
               for( long int i = 0; i < pm.N; i++ )
               {
                   const double a = pm.A[ i + j*pm.N ];
                   if( !( a > 0. ) || !( pm.B[i] > 0. ) || ( pm.ICC && ( pm.ICC[i] == IC_CHARGE || pm.ICC[i] == IC_VOLUME ) ) )
                       continue;
                   const double share = a * std::exp( lnN ) / pm.B[i];
                   if( share > worst && !( share > 1e-6 && redox.undetermined( j ) ) ) { worst = share; jBad = j; }
               }
           }
           if( worst > 1e-6 )
           {
               std::string nm = char_array_to_string( pm.SM[jBad], MAXDCNAME );
               nm.erase( nm.find_last_not_of( ' ' ) + 1 );
               native_trace_decide( "warmzero species=%s share=%.3e zeros=%ld", nm.c_str(), worst, (long)zj.size() );
               ipm_logger->debug( "Warm start: {} stayed at 0 but should hold {:.3g} of an element; the call starts cold", nm, worst );
               pm.MK = 2;
           }
       }
   }
   // pa_IpmTwinSplit: two copies of a solid solution left at one composition where they should split
   // (a warm start keeps them equal): solve again from a cold start
   if( pm.MK != 2 && pm.pNP && IAstatus == false && WarmTwinSplitCheck() )
       pm.MK = 2;
   // an absent solid solution that its own exact index calls supersaturated: solve again from a cold start
   if( pm.MK != 2 && pm.pNP && IAstatus == false && WarmAbsentSolutionCheck() >= 0 )
       pm.MK = 2;
   // testing results
   if( pm.MK == 2 )
   {	if( pm.pNP )
        {                     // SIA mode failed
            pm.pNP = 0;
            pm.MK = 0;
            Reset_uDD( 0L, uDDtrace );  // resetting u divergence detector
            goto FORCED_AIA;  // Trying again with AIA set after bad SIA
         }
        else {                 // AIA mode failed
           if( nCNud <= 0L )   // Generic AIA IPM failure, except the case of u divergence
               Error( pm.errorCode ,pm.errorBuf );
           // Now trying again with AIA down to cnr-2 IPM iteration, no PhaseSelection()
           // and possibly cleanup only for species with much lower activity than concentration
           pm.ITG = 0;
           goto FORCED_AIA;
       }
   }
   pm.FitVar[0] = bfc_mass();  // getting total mass of solid phases in the system

   // Exact-zero census of the answer, into the trace: an interior-point method cannot produce
   // an exact zero, so each zero here was written by an explicit removal step (see the PSSC
   // lines).
   if( FILE* ntf = native_trace_file() )
   {
       long int nzX = 0, nzY = 0, nzPh = 0;
       for( long int j = 0; j < pm.L; j++ )
       {
           if( pm.X[j] == 0. ) nzX++;
           if( pm.Y[j] == 0. ) nzY++;
       }
       for( long int k = 0; k < pm.FI; k++ )
           if( pm.XF[k] == 0. ) nzPh++;
       fprintf( ntf, "ANSWER MK=%ld PZ=%ld K2=%ld ITF=%ld ITG=%ld zeroDC_X=%ld zeroDC_Y=%ld"
                     " of %ld zeroPH=%ld of %ld\n",
                (long)pm.MK, (long)pm.PZ, (long)pm.K2, (long)pm.ITF, (long)pm.ITG,
                (long)nzX, (long)nzY, (long)pm.L, (long)nzPh, (long)pm.FI );
       fflush( ntf );
   }


   // Before the mass-balance repair below: it moves pm.X but not pm.F or pm.U.
   if( !pm.MK && !pm.PZ )
       TraceGrowthCheck();

   // ---- Mass-balance check of the answer this call returns: warn only. Native's cold path
   // does not check the state it returns (a cold call's second MBR is exempt from the strict
   // guard), so the fact is reported instead of changing the verdict. Not NDEBUG-gated.
   // Suppressed when pm.MK/pm.PZ already mark the solution as bad. One O(N*L) pass.
   if( !pm.MK && !pm.PZ )
   {
       long int iRel = -1, iAbs = -1; double rel = 0., absr = 0.;
       native_trace_mb_of( pm, pm.X, iRel, rel, iAbs, absr );
       const double dtExp  = fabs( (double)base_param()->DT );
       const double absCut = ( dtExp < 2. ) ? pm.DHBM : pow( 10., -dtExp );
       // Same per-IC rule the convergence branches apply: with DT == 0 only the
       // relative test exists; with DT != 0 an IC must exceed BOTH.
       bool fails = mb_some_ic_fails( pm, pm.X, base_param()->DT != 0, absCut, base_param()->MbClassRule, (double)base_param()->DT );
       // pa_MbReproject: try to repair the state before reporting it. Restores pm.X unless the
       // worst relative residual strictly improves.
       if( fails && iRel >= 0 && base_param()->MbReproject )
       {
           if( MassBalanceReproject( pm.X ) )
           {
               native_trace_mb_of( pm, pm.X, iRel, rel, iAbs, absr );
               fails = mb_some_ic_fails( pm, pm.X, base_param()->DT != 0, absCut, base_param()->MbClassRule, (double)base_param()->DT );
           }
       }

       if( fails && iRel >= 0 )
           gems_logger->warn(
               "Mass balance not met: element {} is {:.1e}x its tolerance (worst absolute {:.1e} mol, "
               "element {}). The answer is returned unchanged, but a warm (SIA) re-solve would reject it. "
               "Try: set pa_DT (GEMS: Pa_DPV[2]) to -6 or lower so trace elements are judged by an absolute 10^DT mol, or reduce pa_DHB (GEMS: Pa_DHB).",
               char_array_to_string( pm.SB[iRel], MAXICNAME ), rel, absr,
               iAbs >= 0 ? char_array_to_string( pm.SB[iAbs], MAXICNAME ) : std::string( "-" ) );
   }

   if( !pm.MK && !pm.PZ )
   {
       // A warm call needs this check only if the set of present phases is not the one checked last.
       std::vector<char> present( (size_t)pm.FI );
       for( long int k = 0; k < pm.FI; k++ ) present[(size_t)k] = pm.XF[k] > pm.DSM;
       if( !pm.pNP || present != determinacyPhases_ )
       {
           EnergyDeterminacyCheck();
           MakeupDeterminacyCheck();
           determinacyPhases_ = present;
       }
       StrandedElementCheck();
       // The energy of the last descent step can belong to earlier activity coefficients: report that of the answer
       const double gLast = pm.FX;
       pm.FX = AnswerGibbsEnergy();
       if( fabs( pm.FX - gLast ) > 1e-9 * std::max( 1., fabs( gLast ) ) )
           native_trace_decide( "answerenergy last=%.10f answer=%.10f", gLast, pm.FX );
   }

   if( pm.MK || pm.PZ ) // no good solution
       /*TProfil::pm->*/testMulti();
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Main sequence of GEM IPM algorithm implementation.
///  Main place for implementation of diagnostics and setup
///  of IPM precision and convergence
///  rLoop is the index of the primal solution refinement loop (for tracing)
///   or -1 if this is main GEM_IPM call
//
void TMultiBase::GEM_IPM( long int /*rLoop*/ )
{
    long int i, j, eRet, status=0; long int csRet=0;
// bool CleanAfterIPM = true;
    const BASE_PARAM *pa_p = base_param();

#ifdef GEMITERTRACE
  to_text_file( "MultiDumpB.txt" );   // Debugging
#endif

    pm.W1=0; pm.K2=0;         // internal counters and indicators
    pm.Ec = pm.MK = pm.PZ = 0;    // Return codes
    // Per solve, across this call's phase-selection passes (see insBudgetTried).
    insBudgetTried.assign( static_cast<size_t>( pm.FI ), 0 );
    pssInserted.assign( static_cast<size_t>( pm.FI ), 0 );
    pssUndone.assign( static_cast<size_t>( pm.FI ), 0 );
    if(!nCNud && !cnr )
        setErrorMessage( 0, "" , "");  // empty error info
 //   if( TProfil::pm->pa.p.PLLG == 0 )  // Disabled by DK 11.05.2011
 //       TProfil::pm->pa.p.PLLG = 20;  // Changed 28.04.2010 KD

//    if( pm.pULR && pm.PLIM )
//        Set_DC_limits( DC_LIM_INIT );
//          Set_DC_limits( false );

mEFD:  // Mass balance refinement (formerly EnterFeasibleDomain())
     // pa_IpmBrineDryStart: a brine start with almost no water gets more water; the mass balance refinement
     // below restores the balance.
     BrineDryStart( pa_p->IpmBrineDryStart );
     native_trace_stage( pm, pa_p, "MBR", "enter", -1, true );
     eRet = MassBalanceRefinement( pm.K2 ); // Here the MBR() algorithm is called
     native_trace_stage( pm, pa_p, "MBR", "exit", eRet, true );

#ifndef NDEBUG
   if(gems_logger->should_log(spdlog::level::debug)) {
       gems_logger->debug("After MassBalanceRefinement (eRet={}) - species amounts:", eRet);
       for(int j = 0; j < pm.L; j++)
           gems_logger->debug("  j={} Y={:.6e} X={:.6e}", j, pm.Y[j], pm.X[j]);
   }
#endif

#ifdef GEMITERTRACE
to_text_file( "MultiDumpC.txt" );   // Debugging
#endif

// STEPWISE (2)  - stop point to examine output from EFD()
STEP_POINT("After FIA");

    switch( eRet )
    {
     case 0:  // OK
         break;
     case 5:  // Initial Lagrange multiplier for metastability broken for DC
     case 4:  // Initial mass balance broken for IC
     case 3:  // too small step length in descent algorithm
     case 2:  // max number of iterations has been exceeded in MassBalanceRefinement()
     case 1: // degeneration in R matrix  for MassBalanceRefinement()
                 if( pm.pNP )
                 {   // bad SIA mode - trying the AIA mode
                // pa_IpmWarmMbrOptima: after a phase change, a failed warm balance refinement goes to the Optima rescue
                // first; the cold native solve still follows if the rescue fails
                if( pa_p->IpmWarmMbrOptima > 0 && g_ipmNoProgArmed && pm.K2 >= 1 )
                {
                    for( long int jj = 0; jj < pm.L; jj++ ) pm.Y[jj] = pm.X[jj];   // the state before the failed refinement
                    g_ipmNoProgFired = true;
                    native_trace_decide( "warmmbr-optima eRet=%ld k2=%ld", (long)eRet, (long)pm.K2 );
                    ipm_logger->debug( "Warm start: the balance refinement failed after a phase change; Optima continues" );
                    setErrorMessage( 6, "E06IPM: warm balance refinement: ", "the warm balance refinement failed; Optima continues" );
                    Error( pm.errorCode, pm.errorBuf );
                }
                pm.MK = 2;   // Set to check in CalculateEquilibriumState() later on
                TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}  ! PIA->AIA on E04IPM", pm.ITF, pm.ITG, pm.IT);
                goto FORCED_AIA;
   	         }
   	         else
                         Error( pm.errorCode ,pm.errorBuf );
              break;
    }

   // calling the MainIPMDescent() minimization algorithm
   native_trace_stage( pm, pa_p, "IPM", "enter", -1, true );
   eRet = InteriorPointsMethod( status/*, pm.K2*/ );
   native_trace_stage( pm, pa_p, "IPM", "exit", eRet, true );
   if( pa_p->IpmBalanceStep > 0 )
   {
       native_trace_decide( "balancestep-sum mode=%ld tried=%ld kept=%ld short=%ld mbrqr=%ld traceic=%ld elemcut=%ld", (long)pa_p->IpmBalanceStep,
                            (long)s_balTried, (long)s_balKept, (long)s_balShort, (long)s_mbrQrSteps, (long)s_balTraceIC, (long)s_balElemCut );
       ipm_logger->debug( "Mass-balance step part (mode {}): {} passes, {} kept, {} shortened",
                          (long)pa_p->IpmBalanceStep, s_balTried, s_balKept, s_balShort );
   }

#ifndef NDEBUG
   if(gems_logger->should_log(spdlog::level::debug)) {
       gems_logger->debug("After InteriorPointsMethod (eRet={}, status={}) - species amounts:", eRet, status);
       for(int j = 0; j < pm.L; j++)
           gems_logger->debug("  j={} Y={:.6e} X={:.6e}", j, pm.Y[j], pm.X[j]);
   }
#endif

#ifdef GEMITERTRACE
to_text_file( "MultiDumpD.txt" );   // Debugging
#endif

  // STEPWISE (3)  - stop point to examine output from IPM()
   STEP_POINT("After IPM");

// Diagnostics of IPM results
   switch( eRet )
   {
   case 0:  // OK
 #ifndef NDEBUG
       if(gems_logger->should_log(spdlog::level::debug)) {
           gems_logger->debug("Before CalculateActivityCoefficients:");
           for(int j = 0; j < pm.L; j++)
               gems_logger->debug("  j={} Y={:.6e} X={:.6e} W={:.6e} F={:.6e} lnGam={:.6e}",
                                  j, pm.Y[j], pm.X[j], pm.W[j], pm.F[j], pm.lnGam[j]);
       }
#endif

       CalculateActivityCoefficients(LINK_PP_MODE);
#ifndef NDEBUG
       if(gems_logger->should_log(spdlog::level::debug)) {
           gems_logger->debug("After CalculateActivityCoefficients:");
           for(int j = 0; j < pm.L; j++)
               gems_logger->debug("  j={} Y={:.6e} X={:.6e} W={:.6e} F={:.6e} lnGam={:.6e}",
                                  j, pm.Y[j], pm.X[j], pm.W[j], pm.F[j], pm.lnGam[j]);
       }
#endif
       break;
     case 2:  // max number of iterations has been exceeded in InteriorPointsMethod()
     case 1: // degeneration in R matrix  for InteriorPointsMethod()
         if( pm.pNP )
         {   // bad PIA mode - trying the AIA mode
                pm.MK = 2;   // Set to check in CalculateEquilibriumState() later on
                TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}   ! PIA->AIA on E06IPM", pm.ITF, pm.ITG, pm.IT);
                goto FORCED_AIA;
         }

         TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}   AIA: DX->1e-4, DHBM->1e-6 on E06IPM", pm.ITF, pm.ITG, pm.IT);
         Error( pm.errorCode, pm.errorBuf );
         break;
     case 3:  // bad CalculateActivityCoefficients() status in SIA mode
     case 4: // Mass balance broken after DualTh recover of DC amounts
         if( pm.pNP )
         {   // bad SIA mode - trying the AIA mode
                pm.MK = 2;   // Set to check in CalculateEquilibriumState() later on
	        goto FORCED_AIA;
         }
         Error( pm.errorCode, pm.errorBuf );
         break;
     case 5: // Divergence in dual solution approximation
                // no or only partial cleanup can be done
         pm.MK = 2;   // Set to check in CalculateEquilibriumState() later on
         if( pm.pNP )
         {   // bad SIA mode - trying the AIA mode 
              goto FORCED_AIA;
         }
         goto FORCED_AIA; // even if in AIA, start over and go until r-1 then finish and do MBR
         break;
   }

   // Here the entry to new PSSC() module controlled by PC >= 2
   if( pa_p->PC >= 2 && nCNud <= 0 ) // only if there is no divergence in the dual solution
   {
       long int ps_rcode, k_miss, k_unst, cleanupStatus = 1;
       if( pa_p->PC > 2 )
           cleanupStatus = 0; // in this case separate SpeciationCleanup() is called

#ifndef NDEBUG
       if(gems_logger->should_log(spdlog::level::debug)) {
           gems_logger->debug("Before PhaseSelectionSpeciationCleanup - species amounts:");
           for(int i = 0; i < pm.N; i++)
               gems_logger->debug("  x[{}] = {:.6e}", i, pm.X[i]); // or whatever the species array is
       }
#endif
       ps_rcode = PhaseSelectionSpeciationCleanup( k_miss, k_unst, cleanupStatus );

       // pa_MbReproject, second call site: PSSC's speciation cleanup can zero or raise single
       // species without looking at the mass balance and leaves the repair to the next MBR, which
       // on a warm call carries the strict guard. Applied only when no phase was inserted
       // (k_miss < 0); with an insertion MBR must re-equilibrate. A correction that would undo a
       // phase elimination fails the method's own acceptance test and is reverted. PSSC works on
       // pm.Y, so pm.Y is repaired (pm.X and derived values re-synchronised on success).
       // A partial repair is kept: pm.Y here is the start of the next iterations, not the answer.
       if( k_miss < 0 && base_param()->MbReproject )
           MassBalanceReproject( pm.Y, true );

#ifndef NDEBUG
       if(gems_logger->should_log(spdlog::level::debug)) {
           gems_logger->debug("After PhaseSelectionSpeciationCleanup - species amounts:");
           for(int i = 0; i < pm.N; i++)
               gems_logger->debug("  x[{}] = {:.6e}", i, pm.X[i]);
           gems_logger->debug("cleanupStatus={}, k_miss={}, k_unst={}", cleanupStatus, k_miss, k_unst);
       }

       if(gems_logger->should_log(spdlog::level::debug)) {
           gems_logger->debug("After PSSC - Y vs W:");
           for(int j = 0; j < pm.L; j++)
               if(pm.Y[j] > min(pm.lowPosNum, pm.DcMinM))
                   gems_logger->debug("  j={} Y={:.6e} W={:.6e} ratio={:.3f}",
                                      j, pm.Y[j], pm.W[j],
                                      pm.W[j] > 0 ? pm.Y[j]/pm.W[j] : 0.0);
       }
#endif

  // STEPWISE (3)  - stop point to examine output from SpeciationCleanup()
  STEP_POINT("After PSSC()");

       switch( ps_rcode )  // analyzing return code of PSSC()
       {
             case 1:   // IPM solution is final and consistent, no phases were inserted
                       pm.PZ = 0;
                       break;
             case 0:   // some phases were inserted and a new IPM loop is needed
                      TNode::ipmlog_file->trace("ITF={} ITG={} K2={} k_miss={}  k_unst={}  ! (new Selekt loop)",
                                    pm.ITF, pm.ITG, pm.K2, k_miss, k_unst);
                      pm.PZ = 1;
                      goto mEFD;
             default:
             case -1:  // the IPM solution is inconsistent after 5 phase insertion loops
             {
                 std::string pmbuf = std::to_string(k_miss)+ ": ";
                 if(k_miss >=0 )
                     pmbuf += name_for_message(pm.SF[k_miss],20);
                 std::string pubuf = std::to_string(k_unst)+ ": ";
                 if(k_unst >=0 )
                    pubuf += name_for_message(pm.SF[k_unst],20);

                 std::string buf = " Computed phase assemblage remains inconsistent after 5 phase selection loops.\n"
                                    " Problematic phase(s): ";
                 buf +=  pmbuf + "  " + pubuf +"\n";
                 setErrorMessage( 8, "W08IPM: PSSC():", buf.c_str() );
                 if( pm.pNP )
                 {   // bad SIA mode - there are inconsistent phases after 5 attempts. Attempting AIA mode
                         pm.MK = 2;   // Set to check in CalculateEquilibriumState() later on
                         TNode::ipmlog_file->trace("ITF={} ITG={}  IT={} k_miss={}  k_unst={} ! PIA->AIA on E08IPM (Selekt)",
                                                  pm.ITF, pm.ITG, pm.IT, k_miss, k_unst);
                         goto FORCED_AIA;
                 }
                 else
                 { pm.PZ = 2; // IPM solution could not be improved in PhaseSelect() -
                                //   therefore, some inconsistent phases remain
                   // return;
                 }
             }
       } // end switch

   }
   else if( pa_p->PC == 1 && nCNud <= 0 ) // Old PhaseSelect() mode PC = 1
   {
       //=================== calling old Phase Selection algorithm =====================
        long int ps_rcode, k_miss, k_unst, RaiseZeroDCs = 0;

        ps_rcode = PhaseSelect( k_miss, k_unst, RaiseZeroDCs );

        if( (ps_rcode == 0 || ps_rcode == 1) && pa_p->PRD != 0 )
            // This block is calling the separate cleanup speciation function
        {
           double AmThExp, AmountThreshold, ChemPotDiffCutoff = 1e-2;
     //      long int eRet;

           AmThExp = abs(pa_p->PRD);
           if( AmThExp < 4.)
               AmThExp = 4.;
           AmountThreshold = pow(10,-AmThExp);
           if( pa_p->GAS > 1e-6 )
                ChemPotDiffCutoff = pa_p->GAS;
           for( j=0; j<pm.L; j++ )
               pm.XY[j]=pm.Y[j];    // Storing a copy of speciation vector
           csRet = SpeciationCleanup( AmountThreshold, ChemPotDiffCutoff );
           if( csRet == 1 || csRet == 2 || csRet == -1 || csRet == -2 )
           {  //  Significant cleanup has been done - mass balance refinement is necessary
              TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
              for( j=0; j<pm.L; j++ )
                  pm.X[j]=pm.Y[j];
              TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
              CalculateConcentrations( pm.X, pm.XF, pm.XFA );  // also ln activities (DualTh)

 // STEPWISE (3)  - stop point to examine output from SpeciationCleanup()
  STEP_POINT("After Cleanup");
           }
           if( csRet != 0 )  {   // Cleanup removed something
      //         for( j=0; j<pm.L; j++ )   // restoring the Y vector
      //             pm.Y[j]=pm.XY[j];
               pm.W1 = 1;
     //          goto mEFD;   // Forced after cleanup ( check what to do with pm.K2 )
           }
        } // end cleanup

        CalculateActivityCoefficients( LINK_PP_MODE);

        switch( ps_rcode )
           {
              case 1:   // IPM solution is final and consistent, no phases were inserted
                        pm.PZ = 0;
                        break;
              case 0:   // some phases were inserted and a new IPM loop is needed
                        TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}  K2={} k_miss={}  k_unst={}  ! (new Selekt loop)",
                                     pm.ITF, pm.ITG, pm.IT, pm.K2, k_miss, k_unst);
                        pm.PZ = 1;
                        goto mEFD;
              default:
              case -1:  // the IPM solution is inconsistent after 3 phase selection loops
              {
                  std::string pmbuf = std::to_string(k_miss)+ ": ";
                  if(k_miss >=0 )
                       pmbuf += name_for_message(pm.SF[k_miss],20);
                  std::string pubuf = std::to_string(k_unst)+ ": ";
                  if(k_unst >=0 )
                      pubuf += name_for_message(pm.SF[k_unst],20);

                  std::string buf = " Computed phase assemblage remains inconsistent after 3 phase selection loops.\n"
                                    " Problematic phase(s): ";
                  buf +=  pmbuf + "  " + pubuf +"\n";
                  setErrorMessage( 8, "W09IPM: Phase Selection:", buf.c_str() );
                  if( pm.pNP )
                  {   // bad SIA mode - there are inconsistent phases after 3 attempts. Attempting AIA mode
                      pm.MK = 2;   // Set to check in CalculateEquilibriumState() later on
                      TNode::ipmlog_file->trace("ITF={} ITG={}  IT={} k_miss={}  k_unst={}  ! PIA->AIA on E08IPM (Selekt)",
                                               pm.ITF, pm.ITG, pm.IT, k_miss, k_unst);
                      goto FORCED_AIA;
                  }
                  else
                  { pm.PZ = 2; // IPM solution could not be improved in PhaseSelect() -
                                 //   therefore, some inconsistent phases remain
                    // return;
                  }
              }
        } // end switch
   }  // end old PhaseSelect
/*
   if( pa->p.PRD != 0 && !( pa->p.PC == 2 || pa->p.PC == 1 ) && nCNud <= 0 )
   {    // This block is calling the selarate cleanup speciation function
      double AmThExp, AmountThreshold, ChemPotDiffCutoff = 1e-2;
//      long int eRet;

      AmThExp = (double)abs(pa->p.PRD);
      if( AmThExp < 4.)
          AmThExp = 4.;
      AmountThreshold = pow(10,-AmThExp);
      if( pa->p.GAS > 1e-6 )
           ChemPotDiffCutoff = pa->p.GAS;
      for( j=0; j<pm.L; j++ )
          pm.XY[j]=pm.Y[j];    // Storing a copy of speciation vector
      csRet = SpeciationCleanup( AmountThreshold, ChemPotDiffCutoff );
      if( csRet == 1 || csRet == 2 || csRet == -1 || csRet == -2 )
      {  //  Significant cleanup has been done - mass balance refinement is necessary
         TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
         for( j=0; j<pm.L; j++ )
             pm.X[j]=pm.Y[j];
         TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
         CalculateConcentrations( pm.X, pm.XF, pm.XFA );  // also ln activities (DualTh)

// STEPWISE (3)  - stop point to examine output from SpeciationCleanup()
   STEP_POINT("After Cleanup");

      }
      if( csRet != 0 )  {   // Cleanup removed something
 //         for( j=0; j<pm.L; j++ )   // restoring the Y vector
 //             pm.Y[j]=pm.XY[j];
          pm.W1 = 1;
//          goto mEFD;   // Forced after cleanup ( check what to do with pm.K2 )
      }
   } // end cleanup
*/
   if( pa_p->PC == 3 )
        XmaxSAT_IPM2();  // Install upper limits to xj of surface species (questionable)!

  if( nCNud <= 0 )
  {
#if SPDLOG_ACTIVE_LEVEL <= SPDLOG_LEVEL_DEBUG
       if(gems_logger->should_log(spdlog::level::debug)) {
           gems_logger->debug("W and F arrays before second MBR:");
           for(int j = 0; j < pm.L; j++)
               if(pm.Y[j] > min(pm.lowPosNum, pm.DcMinM))
                   gems_logger->debug("  j={} Y={:.6e} W={:.6e} F={:.6e}", j, pm.Y[j], pm.W[j], pm.F[j]);
       }
#endif
    native_trace_stage( pm, pa_p, "MBR", "enter", -1, true );
    eRet = MassBalanceRefinement( pm.K2 ); // Mass balance improvement in all normal cases
    native_trace_stage( pm, pa_p, "MBR", "exit", eRet, true );
    switch( eRet )
    {
      case 0:  // OK - refinement of concentrations and activity coefficients
        for( j=0; j<pm.L; j++ )
           pm.X[j]=pm.Y[j];
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
        CalculateConcentrations( pm.X, pm.XF, pm.XFA );  // also ln activities (DualTh)
        if( pm.PD >= 2 )
        {
           CalculateActivityCoefficients( LINK_UX_MODE);
        }
        break;
     case 5:  // Cleaned-up Lagrange multiplier for metastability broken for DC
     case 4:  // Cleaned-up mass balance broken for IC
     case 3:  // too small step length in MB refinement algorithm after cleanup
     case 2:  // max number of iterations has been exceeded in MassBalanceRefinement()
     case 1: // degeneration of R matrix in MassBalanceRefinement() after cleanup
             if( pm.pNP )
             {   // bad SIA mode - trying the AIA mode
                // pa_IpmWarmMbrOptima: a warm call whose balance refinement fails goes to the Optima rescue first,
                // as a stop without progress does; the cold native solve still follows if the rescue fails
                if( pa_p->IpmWarmMbrOptima > 0 && g_ipmNoProgArmed )
                {
                    for( j = 0; j < pm.L; j++ ) pm.Y[j] = pm.X[j];   // the state before the failed refinement
                    g_ipmNoProgFired = true;
                    native_trace_decide( "warmmbr-optima eRet=%ld", (long)eRet );
                    ipm_logger->debug( "Warm start: the balance refinement failed; Optima continues" );
                    setErrorMessage( 6, "E06IPM: warm balance refinement: ", "the warm balance refinement failed; Optima continues" );
                    Error( pm.errorCode, pm.errorBuf );
                }
                pm.MK = 2;   // Set to check in CalculateEquilibriumState() later on
                TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}  ! PIA->AIA on E04IPM", pm.ITF, pm.ITG, pm.IT);
                goto FORCED_AIA;
             }
             else
               Error( pm.errorCode ,pm.errorBuf );
          break;
   }
 }

   pm.t_end = clock();
   pm.t_elap_sec = double(pm.t_end - pm.t_start)/double(CLOCKS_PER_SEC);
// STEPWISE (4) Stop point after PhaseSelect()
   STEP_POINT("Before Refine()");
//   if( pm.MK == 2 )
//       goto FORCED_AIA;

   TNode::ipmlog_file->trace("ITF={} ITG={}  IT={} MBPRL={}  {}",
       pm.ITF, pm.ITG, pm.IT, pm.W1, ( pm.pNP ? " Ok after PIA": " Ok after AIA"));

FORCED_AIA:   // Finish
   pm.FI1 = 0;  // Recomputing the number of non-zeroed-off phases
   pm.FI1s = 0;
   for( i=0; i<pm.FI; i++ )
   {
       if( pm.YF[i] >= min( pm.PhMinM, 1e-22 ) )  // Check 1e-22 !!!!!
       {
            pm.FI1++;
            if( i < pm.FIs )
                pm.FI1s++;
       }
   }
   for( i=0; i<pm.L; i++)
      pm.G[i] = pm.G0[i];
   // At pm.MK == 1, normal return after successful improvement of mass balance precision
   pm.t_end = clock();   // Fix pure runtime
   pm.t_elap_sec = double(pm.t_end - pm.t_start)/double(CLOCKS_PER_SEC);

#ifdef GEMITERTRACE
to_text_file( "MultiDumpE.txt" );   // Debugging
#endif
}

// ------------------------------------------------------------------------------------------------------
/// Finding out whether the automatic initial approximation is necessary for
/// launching the IPM algorithm.
/// Uses a modified simplex method with two-side constraints (Karpov ea 1997)
/// \return
/// false - OK for IPM
/// true  - OK solved (pure phases only in the system)
//
bool TMultiBase::GEM_IPM_InitialApproximation(  )
{
    long int i, j, k, NN, eCode=-1L;
    double minB;//, sfactor;
    const BASE_PARAM *pa_p = base_param();

#ifdef GEMITERTRACE
to_text_file( "MultiDumpA.txt" );   // Debugging
#endif

// Scaling the IPM numerical controls for the system total amount and minimum b(IC)
    NN = pm.N - pm.E;    // Charge is not checked!
    minB = pm.B[0]; // pa->p.DB;
    for(i=0;i<NN;i++)
    {
        if( pm.B[i] < pa_p->DB )
        {
           if( eCode < 0  )
    	   {
              eCode = i;  // Error state is activated
              pm.PZ = 3;
              std::string buf = "Too small input amount of independent component ";
                          buf += name_for_message(pm.SB[i],3)+" = "+std::to_string(pm.B[i])
                          +" mol. Try: raise its bulk amount, or remove it from the system.";
              setErrorMessage( 20, "W20IPM: IPM Main Descent:", buf.c_str());
    	   }
           else
           {
              addErrorMessage((std::string(", ")+name_for_message(pm.SB[i],3)+" = "+std::to_string(pm.B[i])).c_str());
           }
           pm.B[i] = pa_p->DB;
        }
        if( pm.B[i] < minB )
           minB = pm.B[i];      // Looking for the smallest IC amount
    }

    if( eCode >= 0 )
    {
       /*TProfil::pm->*/testMulti();
       pm.PZ = 0;
       setErrorMessage( -1, "" , "");
    }

    /*sfactor =*/ RescaleToSize( false ); //  replacing calcSfactor();

   bool AllPhasesPure = true;   // Added by DK on 09.03.2010
   // checking if all phases are pure
   for( k=0; k < pm.FI; k++ )
       if( pm.L1[k] > 1 )
           AllPhasesPure = false;
   if( AllPhasesPure == true )  // Provisional
       pm.pNP = 0;  // call SolveSimplex() also in SIA mode!

   // Analyzing if the Simplex LPP approximation is necessary
    if( !pm.pNP  )
    {
        // Preparing to call SolveSimplex() - "cold start"
//    	pm.FitVar[4] = 1.0; // Debugging: no smoothing
//        pm.FitVar[4] = pa->p.AG;  //  initializing the smoothing parameter
        pm.ITaia = 0;             // resetting the previous number of AIA iterations
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
        //      pm.IC = 0.0;  For reproducibility of simplex LPP-based IA?
        pm.PCI = 1.0;
        pm.logCDvalues[0] = pm.logCDvalues[1] = pm.logCDvalues[2] = pm.logCDvalues[3] =
              pm.logCDvalues[4] = log( pm.PCI );  // reset CD sampler array

        // Cleaning vectors of activity coefficients
        for( j=0; j<pm.L; j++ )
        {
            if( noZero(pm.lnGmf[j]) )
                pm.lnGam[j] = pm.lnGmf[j]; // setting up fixed act.coeff. for SolveSimplex()
            else pm.lnGam[j] = 0.;
            pm.Gamma[j] = 1.;
        }
        for( j=0; j<pm.L; j++)
            pm.G[j] = pm.G0[j] + pm.lnGam[j];  // Provisory cleanup 4.12.2009 DK
        if( pm.LO )
        {
           CalculateConcentrations( pm.X, pm.XF, pm.XFA );  // cleanup for aq phase?
           pm.IC = 0.0;  // Important for the LPP-based AIA reproducibility
           if( pm.E && pm.FIat > 0 )
           {
              for( k=0; k<pm.FIs; k++ )
              {
                 long int ist;
                 if( pm.PHC[k] == PH_POLYEL || pm.PHC[k] == PH_SORPTION )
                     for( ist=0; ist<pm.FIat; ist++ ) // loop over surface types
                     {
                        pm.XetaA[k][ist] = 0.0;
                        pm.XetaB[k][ist] = 0.0;
                        pm.XpsiA[k][ist] = 0.0;
                        pm.XpsiB[k][ist] = 0.0;
                        pm.XpsiD[k][ist] = 0.0;
                        pm.XcapD[k][ist] = 0.0;
                     }  // ist
              }  // k
           } // FIat
        }   // LO
//        if( pa->p.PC == 2 )
//           XmaxSAT_IPM2_reset();  // Reset upper limits for surface species
        pm.IT = 0; pm.ITF += 1; // Assuming SolveSimplex() time equal to one iteration of MBR()
//        pm.PCI = 0.0;
     // Calling the simplex LP approximation here
        AutoInitialApproximation( );
        // pa_IpmLevelStart: when every mixed phase can be checked for stability, start from the leveled
        // solution (mixed phases at their best compositions) instead of the simplex vertex.
        bool lvlLeaveOut = false;
        if( pa_p->IpmLevelStart > 0 && !g_ipmLevelOff && !AllPhasesPure )
        {
            bool checkable = true;
            for( k = 0; k < pm.FIs && checkable; k++ )
            {
                const char ph = pm.PHC[k];
                if( pm.L1[k] > 1 && ( ph == PH_AQUEL || ph == PH_GASMIX || ph == PH_PLASMA || ph == PH_FLUID || ph == PH_SORPTION
                                      || ph == PH_POLYEL || ph == PH_ADSORPT || ph == PH_IONEX ) )
                    checkable = false;
            }
            if( checkable )
            {
                std::vector<double> nCg;
                g_tpdStrongSearch = true;
                bool cgOk = ColumnGenerationSeed( nCg, 1e-6 ) && nCg.size() == (size_t)pm.L;
                g_tpdStrongSearch = false;
                // The leveled solution ignores species amount limits: a seed outside them is not used.
                long int outside = 0;
                if( cgOk && pm.DUL && pm.DLL )
                    for( j = 0; j < pm.L; j++ )
                        if( nCg[(size_t)j] > pm.DUL[j] * ( 1. + 1e-9 ) || nCg[(size_t)j] < pm.DLL[j] * ( 1. - 1e-9 ) )
                            outside++;
                if( outside > 0 ) cgOk = false;
                long int inSoln = 0;
                if( cgOk )
                {
                    for( j = 0; j < pm.Ls; j++ ) if( nCg[(size_t)j] > 0. ) inSoln++;
                    for( j = 0; j < pm.L; j++ ) pm.Y[j] = nCg[(size_t)j];
                    // A leveled solution without mixed-phase members shows they cannot form; leave them out, but only
                    // when every phase search finished and none prices below the solution (a feasible start alone shows nothing).
                    lvlLeaveOut = ( pa_p->IpmLevelStart >= 2 && inSoln == 0 && g_cgConverged );
                    g_ipmLevelUsed = true;
                }
                native_trace_decide( "natlvl used=%d insoln=%ld leftout=%d outside=%ld priced=%d", cgOk ? 1 : 0, inSoln, lvlLeaveOut ? 1 : 0, outside, g_cgConverged ? 1 : 0 );
                ipm_logger->debug( "Native start from the leveled solution: used={} mixed-phase members={} left out={}",
                                   cgOk, inSoln, lvlLeaveOut );
            }
        }
// experimental 15.03.10 (probably correct)
        TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
        for( j=0; j< pm.L; j++ )
            pm.X[j] = pm.Y[j];
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );

        // Calculation of mass-balance residuals and DC concentrations in phases
        MassBalanceResiduals( pm.N, pm.L, pm.A, pm.X, pm.B, pm.C);
        CalculateConcentrations( pm.X, pm.XF, pm.XFA );  // also ln activities (DualTh)
//  STEPWISE (0) - stop point for examining results from LPP-based IA
STEP_POINT( "End Simplex" );
        // pa_PsscLimitBounds 2: the simplex start works to pa_EPS and can put a pure-phase amount outside its limits.
        // Such a start is not the answer: it starts at the limits and goes on as an ordinary start, so the
        // species at zero get their trace amounts and the IPM can restore the element totals.
        long int nClip = 0;
        if( AllPhasesPure && base_param()->PsscLimitBounds >= 2 )
        {
            for( j = 0; j < pm.L; j++ )
            {
                if( pm.DUL[j] < 1e6 && pm.Y[j] > pm.DUL[j] ) { pm.Y[j] = pm.DUL[j]; nClip++; }
                else if( pm.DLL[j] > 0. && pm.Y[j] < pm.DLL[j] ) { pm.Y[j] = pm.DLL[j]; nClip++; }
            }
            if( nClip > 0 )
            {
                native_trace_decide( "startclip species=%ld ipm=1", nClip );
                ipm_logger->debug( "IPM solver: the start put {} species outside their limits; they start at the limit and the IPM solves on", nClip );
            }
        }
        if( AllPhasesPure && nClip == 0 )     // bugfix DK 09.03.2010   was if(!pm.FIs)
        {                       // no multi-component phases!
            // This start is the answer, so it must hold the amounts. The linear program leaves out an element that depends on the
            // others in all species (oxygen in oxides); a bulk that does not fit then shows only here.
            {
                double total = 0.;
                for( i = 0; i < pm.N; i++ ) total += std::fabs( pm.B[i] );
                long int iOff = -1;
                double worst = 0., off = 0.;
                for( i = 0; i < pm.N; i++ )
                {
                    double r = -pm.B[i];
                    for( j = 0; j < pm.L; j++ ) r += pm.A[ i + j*pm.N ] * pm.Y[j];
                    const double rel = std::fabs( r ) / std::max( std::fabs( pm.B[i] ), 1e-9 * total );
                    if( rel > worst ) { worst = rel; off = r; iOff = i; }
                }
                if( worst > 1e-6 )
                {
                    native_trace_decide( "purebalance ic=%s rel=%.3e", trace_safe_name( char_array_to_string( pm.SB[iOff], MAXICNAME ) ).c_str(), worst );
                    setErrorMessage( 4, "E04IPM: pure phases: ", fmt::format( "the stable pure phases do not hold the entered amount of {} (difference {:.3g} of it).",
                                     trace_safe_name( char_array_to_string( pm.SB[iOff], MAXICNAME ) ), off / std::max( std::fabs( pm.B[iOff] ), 1e-300 ) ).c_str() );
                    Error( pm.errorCode, pm.errorBuf );
                }
            }
            pm.W1=0; pm.K2=0;               // set internal counters
            pm.Ec = pm.MK = pm.PZ = 0;
#ifdef GEMITERTRACE
to_text_file( "MultiDumpLP.txt" );   // Debugging
#endif

   pm.t_end = clock();
   pm.t_elap_sec = double(pm.t_end - pm.t_start)/double(CLOCKS_PER_SEC);
           pm.FI1 = 0;
           pm.FI1s = 0;
           for( i=0; i<pm.FI; i++ )
           if( pm.YF[i] > 1e-18 )
           {
             pm.FI1++;
             if( i < pm.FIs )
                pm.FI1s++;
           }
           return true; // If so, the GEM problem is already solved !
        }
        // Setting default trace amounts to DCs that were zeroed off
        // pa_FilloutBudget needs the simplex solution (which species the LP zeroed), and
        // DC_RaiseZeroedOff() overwrites it; snapshot only when the budget is on.
        std::vector<double> yLpFill;
        if( FilloutBudgetValue() > 0. )
            yLpFill.assign( pm.Y, pm.Y + pm.L );
        DC_RaiseZeroedOff( lvlLeaveOut ? pm.Ls : 0, pm.L );
        // pa_FilloutBudget: the class constants can ask for more of an element than the system
        // holds. Applied after any fill-out, so it bounds whatever was written.
        ApplyFilloutBudget( yLpFill );
        // this operation greatly affects the accuracy of mass balance!
        TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
        for( j=0; j< pm.L; j++ )
            pm.X[j] = pm.Y[j];
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
        //        if( pa->p.PC == 2 )
        //           XmaxSAT_IPM2_reset();  // Reset upper limits for surface species
        if( pm.PD == 2 /* && pm.Lads==0 */ )
        {
            pm.FitVar[4] = -1.0;   // To avoid smoothing when F0[j] is calculated first time
            CalculateActivityCoefficients( LINK_UX_MODE);
            pm.FitVar[4] = 1.0;
        }
#ifdef GEMITERTRACE
to_text_file( "MultiDumpAA.txt" );   // Debugging
#endif
    }
    else  // Taking previous GEMIPM result as an initial approximation
    {
        // a species the previous Optima answer reported as 0 (pa_OptimaZeroAbsent = 3) starts from the
        // floor amount it had, as it would without the zeroing; pa_WarmFloorSeed = 0 starts them at 0
        g_floorSeedProbe.clear();
        if( FILE* fsp = floorseed_probe_file(); fsp && warm_floor_seed.size() == (size_t)pm.L )
        {
            const double sc = prev_scfact > 0. ? prev_scfact : 1.;
            long int k = 0, jEnd = pm.L1[0];
            for( j = 0; j < pm.L; j++ )
            {
                while( j >= jEnd && k + 1 < pm.FI ) { k++; jEnd += pm.L1[k]; }
                if( !( pm.Y[j] == 0. && warm_floor_seed[(size_t)j] > 0. ) ) continue;
                g_floorSeedProbe.push_back( j );
                fprintf( fsp, "SEED T=%.6f b=", pm.TCc );
                for( long int i = 0; i < pm.N; i++ ) fprintf( fsp, "%s%.10g", i ? "," : "", pm.B[i] / sc );
                fprintf( fsp, " j=%ld dc=%s k=%ld ph=%s phc=%c nk=%ld seed=%.4e falp=%.6g xf=%.6e\n", j,
                         char_array_to_string( pm.SM[j], MAXDCNAME ).c_str(), k,
                         char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ).c_str(), pm.PHC[k], (long)pm.L1[k],
                         warm_floor_seed[(size_t)j] / sc, pm.Falp ? pm.Falp[k] : 0., pm.XF[k] / sc );
            }
        }
        // pa_WarmFloorSeed = 2: a pure phase far from saturation in that answer (index -1 or lower) starts at 0;
        // members of mixed phases keep the seed (a trace gas can hold the redox level)
        const long int floorSeedMode = base_param()->WarmFloorSeed;
        if( floorSeedMode == 2 && warm_floor_seed.size() == (size_t)pm.L && pm.Falp )
        {
            long int nSkip = 0;
            for( long int k = 0, p0 = 0; k < pm.FI; p0 += pm.L1[k], k++ )
                if( pm.L1[k] == 1 && !( pm.Falp[k] > -1. ) )
                    for( j = p0; j < p0 + pm.L1[k] && j < pm.L; j++ )
                        if( pm.Y[j] == 0. && warm_floor_seed[(size_t)j] > 0. ) { warm_floor_seed[(size_t)j] = 0.; nSkip++; }
            if( nSkip )
            {
                native_trace_decide( "warmfloorseed-far species=%ld", nSkip );
                ipm_logger->debug( "Warm start: {} pure phases far from saturation start at 0 (pa_WarmFloorSeed 2)", nSkip );
            }
        }
        if( floorSeedMode == 0 && warm_floor_seed.size() == (size_t)pm.L )
        {
            long int nSkip = 0;
            for( j = 0; j < pm.L; j++ ) if( pm.Y[j] == 0. && warm_floor_seed[(size_t)j] > 0. ) nSkip++;
            if( nSkip )
            {
                native_trace_decide( "warmfloorseed-skip species=%ld", nSkip );
                ipm_logger->debug( "Warm start: {} species set to 0 by the last Optima answer start at 0 (pa_WarmFloorSeed 0)", nSkip );
            }
        }
        else if( warm_floor_seed.size() == (size_t)pm.L )
        {
            long int nSeed = 0;
            double seedSum = 0.;
            for( j = 0; j < pm.L; j++ )
                if( pm.Y[j] == 0. && warm_floor_seed[(size_t)j] > 0. )
                { pm.Y[j] = warm_floor_seed[(size_t)j]; seedSum += pm.Y[j]; nSeed++; }
            if( nSeed )
            {
                native_trace_decide( "warmfloorseed species=%ld mol=%.9e", nSeed, seedSum / ( prev_scfact > 0. ? prev_scfact : 1. ) );
                ipm_logger->debug( "Warm start: {} species set to 0 by the last Optima answer start from their floor amount", nSeed );
            }
        }
        warm_floor_seed.clear();
        TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );
        for( j=0; j< pm.L; j++ )
            pm.X[j] = pm.Y[j];
        TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );

pm.PCI = 1.; // SD 05/05/2010 for smaller number of iterations for systems with adsorbtion

         pm.logCDvalues[0] = pm.logCDvalues[1] = pm.logCDvalues[2] = pm.logCDvalues[3] =
         pm.logCDvalues[4] = log( pm.PCI );  // reset CD sampler array
     if( pm.PD >= 2 /* && pm.Lads==0 */ )
        {
                pm.FitVar[4] = -1.0;   // To avoid smoothing when F0[j] is calculated first time
                CalculateActivityCoefficients( LINK_UX_MODE );
                pm.FitVar[4] = 1.0;
                // if( pm.PD >= 3 )
                   // CalculateActivityCoefficients( LINK_PP_MODE );  // Temporarily disabled (DK 06.07.2009)
        }

        if( pm.pNP <= -1 )
        {  // With raising species and phases zeroed off by SolveSimplex()
           // Setting default trace amounts of DCs that were zeroed off
           DC_RaiseZeroedOff( 0, pm.L );
        }
     }

// STEPWISE (1) - stop point to see IA from old solution or raised LPP IA
STEP_POINT("Before FIA");

    return false;
}

long int TMultiBase::RedoxFreeDropRow() const
{
#ifdef USE_OPTIMA_SOLVER
    if( base_param()->IpmBalanceStep < 2 )
        return -1;
    // An element with two valences among the allowed species rules the row out, whatever the amounts are. That answer
    // is kept until A, the allowed species, the absent elements or the element classes change.
    static thread_local struct { long int N = -1, L = -1; std::vector<double> A; std::vector<char> on, nz, icc; } no;
    auto sameKey = [&]() {
        if( no.N != pm.N || no.L != pm.L || memcmp( no.A.data(), pm.A, sizeof(double) * (size_t)( pm.N * pm.L ) ) != 0 ) return false;
        for( long int j = 0; j < pm.L; j++ ) if( no.on[(size_t)j] != ( pm.DUL[j] > 0. ) ) return false;
        for( long int i = 0; i < pm.N; i++ )
            if( no.nz[(size_t)i] != ( pm.B[i] != 0. ) || no.icc[(size_t)i] != pm.ICC[i] ) return false;
        return true; };
    if( sameKey() )
        return -1;
    const RedoxFreeCheck rf = CheckRedoxFree();
    if( rf.checked && !rf.consistent )
    {
        no.N = pm.N; no.L = pm.L; no.A.assign( pm.A, pm.A + pm.N * pm.L );
        no.on.resize( (size_t)pm.L ); no.nz.resize( (size_t)pm.N ); no.icc.resize( (size_t)pm.N );
        for( long int j = 0; j < pm.L; j++ ) no.on[(size_t)j] = pm.DUL[j] > 0.;
        for( long int i = 0; i < pm.N; i++ ) { no.nz[(size_t)i] = pm.B[i] != 0.; no.icc[(size_t)i] = pm.ICC[i]; }
        return -1;
    }
    if( !rf.exact || !( fabs( rf.excess ) <= 10. * pm.DHBM ) )
        return -1;
    for( long int i = 0; i < pm.N - pm.E; i++ )
        if( pm.ICC[i] == IC_HYDROGEN )
            return i;
#endif
    return -1;
}

// ------------------- ------------------ ----------------
/// Calculation of a feasible IPM approximation, refinement of the mass balance.
//
/// Algorithm: see Karpov, Chudnenko, Kulik 1997 Amer.J.Sci. vol 297 p. 798-799
/// (Appendix B)
//
/// Control: MaxResidualRatio, 0 (deactivated), > DHBM and < 1 - accuracy for
///     "trace" independent components (max residual for i should not exceed
///     B[i]*MaxResidualRatio)
//
/// \param WhereCalledFrom, 0 - at entry after automatic LPP-based IA;
///                         1 - at entry in SIA (start without SolveSimplex()
///                         2 - after post-IPM cleanup
///                         3 - additional (after PhaseSelection)
/// \return  0 -  OK,
///          1 -  no SLE solution at the specified precision pa.p.DHB
///          2  - used up more than pa.p.DP iterations
///          3  - too small step length (< 1e-6), no descent possible
///          4  - error in Initial mass balance residuals (debugging)
///          5  - error in MetastabilityLagrangeMultiplier() (debugging)
//
long int TMultiBase::MassBalanceRefinement( long int WhereCalledFrom )
{
    long int IT1;
    long int I, J, Z,  N, sRet, iRet=0, j, jK;
    double LM;//, pmp_PCI;
    const BASE_PARAM *pa_p = base_param();
    // A relative balance below this cannot be told from the rounding of the sum over the species: with a smaller pa_DHB the
    // test would pass or fail by chance.
    const double relTol = std::max( pm.DHBM, 5e-15 );

    ErrorIf( !pm.MU || !pm.W, "MassBalanceRefinement()",
                              "Error of memory allocation for pm.MU or pm.W." );

    // calculation of total mole amounts of phases
    TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA );

//    if( pm.PLIM )
//        Set_DC_limits(  DC_LIM_INIT );

    // Adjustment of primal approximation according to kinetic constraints
    // Now returns <0 (OK) or index of DC that caused a problem
    jK = MetastabilityLagrangeMultiplier();
    if( jK >= 0 )
    {  // Experimental
        std::string buf = "(EFD("+std::to_string(WhereCalledFrom);
                    buf += ")) Invalid initial Lagrange multiplier for metastability-constrained DC ";
                    buf += name_for_message( pm.SM[jK], MAXDCNAME);
        setErrorMessage( 17, "E17IPM: Mass Balance Refinement: ", buf.c_str());
        native_trace_mbr_exit( pm, pa_p, "metastability", WhereCalledFrom, -1, 5, false );
        return 5;
    }


//----------------------------------------------------------------------------
// BEGIN:  main loop
    // AbsMbCutoff_stall computed once before the loop —
    // mirrors the convergence check logic for the combined mode
    double AbsMbCutoff_stall = pm.DHBM;
    g_solverWork.mbr++;
    // pa_IpmBalanceStep = 2 on a redox-free bulk: the H balance follows from the O and charge balances and is not tested.
    const long int hDrop = RedoxFreeDropRow();
    if( hDrop >= 0 )
        native_trace_decide( "mbr-hdrop from=%ld", (long)WhereCalledFrom );
#ifdef USE_OPTIMA_SOLVER
    else if( base_param()->IpmBalanceStep >= 2 && native_trace_file() )
    {
        const RedoxFreeCheck rf = CheckRedoxFree();
        if( rf.free && !rf.exact )   // H2, O2 or a second valence: the H balance stays tested
            native_trace_decide( "mbr-hdrop-inexact from=%ld", (long)WhereCalledFrom );
    }
#endif
    // Track previous max residual to detect oscillation
    double prev_maxResidual = std::numeric_limits<double>::max();
    long int stalledIter = 0;

    // Best-residual tracking. Every early exit below (LM too small, stall detector, pa_p->DP
    // exhausted) returns whatever pm.Y holds at that moment, which need not be the best state
    // MBR visited. bestY snapshots pm.Y at the iteration with the smallest ResidualMetric(),
    // before that iteration's update. It can only replace the returned state by one with a
    // strictly smaller residual, and only on exits that are already non-ideal.
    // In plain words: if the mass-balance step gives up, return the best point it found, not
    // the last one.
    std::vector<double> bestY( pm.L );
    double bestResidual = std::numeric_limits<double>::max();
    bool haveBest = false, trRestored = false;

    // Worst normalised mass-balance residual over all N ICs (> 1: some IC is outside its
    // tolerance), with the same tolerance logic as the per-IC checks below but always over
    // the full range, so states from different iterations are comparable.
    auto ResidualMetric = [&]( long int* worstIC = nullptr, bool* worstAbs = nullptr, double* namedRatio = nullptr ) -> double
    {
        double worst = 0., worstNamed = -1.;
        // With pa_MbClassRule, a trace IC keeps its relative tolerance, as in the convergence test below.
        double traceB = 0., absCls = 0.;
        const bool classRule = pa_p->MbClassRule > 0.;
        if( classRule )
        {   for( long int ii=0; ii<pm.N-pm.E; ii++ ) traceB = std::max( traceB, pm.B[ii] );
            traceB *= pa_p->MbClassRule;
            // a major IC is judged on the absolute cutoff alone, as in the class-rule test below
            const double e = fabs( (double)pa_p->DT );
            absCls = ( e >= 2. ) ? pow( 10., -e ) : pm.DHBM * 1e5; }
        for( long int ii=0; ii<pm.N; ii++ )
        {
            if( ii == hDrop ) continue;
            double denom = pm.B[ii] * relTol;
            const bool isTrace = ( ii < pm.N - pm.E && pm.B[ii] < traceB );
            const double relDenom = denom;
            if( classRule && ii < pm.N - pm.E && !isTrace )
                denom = absCls;
            else if( pa_p->DT && !isTrace )
                denom = std::max( denom, AbsMbCutoff_stall );
            if( denom <= 0. )
                denom = ( pm.DHBM > 0. ? pm.DHBM : 1e-16 );
            const double ratio = fabs(pm.C[ii]) / denom;
            // the message names only a row the convergence test checks (not the charge row)
            if( ratio > worstNamed && ii < pm.N - pm.E )
            {   worstNamed = ratio;
                if( worstIC ) *worstIC = ii;
                if( worstAbs ) *worstAbs = ( denom != relDenom ); }
            worst = std::max( worst, ratio );
        }
        if( namedRatio ) *namedRatio = std::max( worstNamed, 0. );
        return worst;
    };

    for( IT1=0; IT1 < pa_p->DP; IT1++, pm.ITF++ )
    {
        // get size of task
        pm.NR=pm.N;
        if( pm.LO )
        {   if( pm.YF[0] < pm.DSM && pm.YFA[0] < pm.XwMinM ) // fixed 30.08.2009 DK
                 pm.NR= pm.N-1;
        }
        N=pm.NR;
       // Calculation of mass-balance residuals in IPM
       MassBalanceResiduals( pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C);
       // Testing mass balance residuals
       Z = pm.N - pm.E;
       if( pa_p->MbClassRule > 0. )
       {
           // pa_MbClassRule (default 0 takes the branches below unchanged): a relative
           // threshold for trace ICs and an absolute one for major ICs, classified by ratio to
           // the largest IC (scale-invariant under pa_DG rescaling).
           double maxB = 0.;
           for( I=0; I<Z; I++ )
               if( pm.B[I] > maxB ) maxB = pm.B[I];
           double AbsMbCutoff_cls;
           {
               const double e = fabs( (double)pa_p->DT );
               // |DT| >= 2 names the major absolute cutoff; otherwise fall back so the switch
               // works alone.
               AbsMbCutoff_cls = ( e >= 2. ) ? pow( 10., -e ) : pm.DHBM * 1e5;
               if( e >= 2. ) AbsMbCutoff_stall = AbsMbCutoff_cls;
           }
           const double traceB = pa_p->MbClassRule * maxB;
           for( I=0; I<Z; I++ )
           {
               if( I == hDrop ) continue;
               const bool isTrace = ( pm.B[I] < traceB );
               if( isTrace ? ( fabs(pm.C[I]) > pm.B[I] * relTol )
                           : ( fabs(pm.C[I]) > AbsMbCutoff_cls ) )
                   break;
           }
       }
       else if( !pa_p->DT )
       {   // relative balance accuracy for all ICs
           for( I=0;I<Z;I++ )
             if( I != hDrop && fabs(pm.C[I]) > pm.B[I] * relTol )
               break;
       }
       else { // combined balance accuracy - an absolute floor under the relative test
           // An IC counts as not converged only if it exceeds both thresholds, i.e. the bar is
           // max(absolute, relative) per IC: a trace IC is judged on the absolute cutoff, a
           // major one keeps its relative bar. Only projects that set pa_DT take this branch
           // (|DT| >= 2 names the absolute cutoff as 10^-|DT|). This makes the test physical;
           // it does not remove a degeneracy the test is detecting.
           double AbsMbAccExp, AbsMbCutoff;
           AbsMbAccExp = abs( pa_p->DT );
           if( AbsMbAccExp < 2. )  // If DT is set to 1 or -1 then DHBM is used also as the absolute cutoff
               AbsMbCutoff = pm.DHBM;
           else
           {
               AbsMbCutoff = pow( 10, -AbsMbAccExp );
               AbsMbCutoff_stall = pow( 10., -AbsMbAccExp );
           }
           for( I=0;I<Z;I++ )
              if( I != hDrop && fabs( pm.C[I]) > AbsMbCutoff && fabs(pm.C[I]) > pm.B[I] * relTol )
                  break;
       }
       // Best-residual snapshot: pm.C[] is this iteration's residual for the pre-update pm.Y.
       {
           double curResidual = ResidualMetric();
           if( curResidual < bestResidual )
           {
               bestResidual = curResidual;
               for( j=0; j<pm.L; j++ )
                   bestY[j] = pm.Y[j];
               haveBest = true;
           }
       }

       if( I == Z ) // balance residuals OK
       { // very experimental - updating activity coefficients
           for( j=0; j< pm.L; j++ )
               pm.X[j] = pm.Y[j];
           TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
           //        if( pa->p.PC == 2 )
           //           XmaxSAT_IPM2_reset();  // Reset upper limits for surface species
           if( pm.PD == 2 /* && pm.Lads==0 */ )
           {
//               CalculateConcentrations( pm.X, pm.XF, pm.XFA );
               CalculateActivityCoefficients( LINK_UX_MODE);
           }
           if(iRet==1) {
               iRet=0;  // no SLE solution on internal iterations SD 02/2026
           }
           native_trace_mbr_exit( pm, pa_p, "converged", WhereCalledFrom, IT1, iRet, trRestored );
           return iRet;       // mass balance refinement finished OK
       }

       WeightMultipliers( true );  // creating R matrix
       // Assembling and solving the system of linearized equations
       sRet = MakeAndSolveSystemOfLinearEquations( N, true );

       if( sRet == 1 )  // error: no SLE solution!
       {
           iRet = 1;
           std::string buf = "(EFD("+std::to_string(WhereCalledFrom)+ ")";
           buf += "Degeneration in R matrix (fault in SLE solver).\n"
                  "Mass balance cannot be improved, not possible to proceed.";
           setErrorMessage( 5, "E05IPM: Mass Balance Refinement: " , buf.c_str() );
           gems_logger->debug(buf);   // the solve goes on; a failed solve reports the error itself
       }
       else
           iRet = 0;  // reset: matrix was singular in a previous iteration but recovered —
               // stale Uefd was used for MU descent direction in the failed iteration,
               // subsequent iterations may succeed as Y evolves away from singularity

      // SOLVED: solution of linear matrix has been obtained
         //          pm.PCI = calcDikin( N, true);
      /*pmp_PCI =*/ DikinsCriterion( N, true);  // calc of MU values and Dikin criterion

      LM = StepSizeEstimate( true ); // Estimation of the MBR() iteration step size LM

      if( LM < 1e-6 ) //SD 1e-6 was
      {  // Experimental
          iRet = 3;
          std::string buf = "(MBR("+std::to_string(WhereCalledFrom);
                      buf += ")): Too small LM step size - cannot converge (check pa_DG, GEMS: Pa_DG)";
          setErrorMessage( 3, "E03IPM: Mass Balance Refinement", buf.c_str() );
          break;
       }
      if( LM > 1.)
         LM = 1.;
      ipm_logger->trace("LM {}", LM);

      // calculation of new primal solution approximation
      // from step size LM and the gradient vector MU
      for(J=0;J<pm.L;J++)
            pm.Y[J] += LM * pm.MU[J];

      // Stall detection: exit early if residuals are no longer improving
      // for 3 consecutive iterations. Gated behind pa_p->PSTALL (default 1,
      // preserving prior behavior) -- with it disabled, a stalled run no
      // longer exits early and instead keeps iterating until pa_p->DP is
      // exhausted, surfacing as a real "Maximum allowed number of MBR
      // iterations exceeded" failure below instead of a silent iRet=0.
      if( pa_p->PSTALL )
      {
          double maxDeltaY = 0.0;
          for( J=0; J<pm.L; J++ )
              maxDeltaY = std::max( maxDeltaY, fabs(pm.MU[J]) * LM );

          // Stall detection: compute max residual across all failing active ICs
          // Start from I — ICs before I already passed the convergence check
          double cur_maxResidual = 0.0;
          bool any_failing = false;
          bool degenerate_cause = false;
          for( long int II=I; II<pm.N; II++ )
          {
              bool ic_failing;
              double ic_tol = pm.B[II] * relTol;
              if( !pa_p->DT )
                  ic_failing = fabs(pm.C[II]) > ic_tol;
              else
                  ic_failing = fabs(pm.C[II]) > AbsMbCutoff_stall ||
                               fabs(pm.C[II]) > ic_tol;
              if( ic_failing )
              {
                  if( pm.B[II] >= pm.DcMinM )
                  {
                      // Non-negligible IC is failing — not purely degenerate
                      any_failing = true;
                      cur_maxResidual = std::max( cur_maxResidual, fabs(pm.C[II]) );
                      degenerate_cause = false;  // permanently cleared
                  }
                  else if( !any_failing )
                  {
                      // Negligible IC failing, no non-negligible failures yet
                      degenerate_cause = true;
                  }

                  //if( pm.B[II] < 1e-15 ) // need to remove hardcoded value
                  //{
                  //  gems_logger->warn("MBR({}): B[{}]={:.3e}", WhereCalledFrom, II, pm.B[II]);
                  //  iRet = 0; // treat as degenerate but not physically negligible, to avoid triggering AIA fallback
                  //}
              }
          }

          bool stalled = false;
          if( any_failing )
          {
              // Stall if residuals are not improving AND steps are tiny
              // relative to the residual magnitude
              if( maxDeltaY < cur_maxResidual * pm.DHBM )
                  stalled = true;
              // Also stall if residuals are oscillating (not decreasing)
              if( cur_maxResidual >= prev_maxResidual * 0.999 )
                  stalledIter++;
              else
              {
                  stalledIter = 0;  // residuals improving, reset
                  prev_maxResidual = cur_maxResidual;
              }
          }

          if( stalled || stalledIter >= 10 )
          {
              gems_logger->debug("MBR({}): stall at IT1={} stalledIter={} "
                                     "maxDeltaY={:.3e} curRes={:.3e} prevRes={:.3e}",
                                     WhereCalledFrom, IT1, stalledIter,
                                     maxDeltaY, cur_maxResidual, prev_maxResidual);
              // Reset iRet if stall is caused only by physically degenerate ICs:
              // - degeneracy is due to negligible bulk amount, not numerical failure
              // - active ICs have converged sufficiently
              // - returning iRet=1 would incorrectly trigger AIA fallback
              // if( iRet == 1 && degenerate_cause )
                  iRet = 0;
              break;
          }
      }

// STEPWISE (5) Stop point at end of iteration of FIA()
STEP_POINT("FIA Iteration");

}  /* End loop on IT1 */
//----------------------------------------------------------------------------

    // Best-residual restore. Every path reaching this point is a non-ideal exit (LM too small,
    // stall detector, or pa_p->DP exhausted). If the in-loop snapshot has a strictly smaller
    // residual than the state about to be returned, put it back.
    if( haveBest )
    {
        MassBalanceResiduals( pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C );
        double curResidualFinal = ResidualMetric();
        if( bestResidual < curResidualFinal )
        {
            gems_logger->debug("MBR({}): restoring best-residual state (best={:.3e} vs current={:.3e})",
                               WhereCalledFrom, bestResidual, curResidualFinal);
            for( j=0; j<pm.L; j++ )
                pm.Y[j] = bestY[j];
            MassBalanceResiduals( pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C );
            trRestored = true;
        }
    }

    //  Prescribed mass balance precision cannot be reached
                    // Temporary workaround for pathological systems 06.05.2010 DK
    // pa_IpmBalanceStep = 2: when the refinement ends outside the balance tolerance, finish with up to five passes of
    // the balance correction of the IPM step (weights: squared amounts). A pass is kept only if it makes the worst
    // residual smaller.
    if( pa_p->IpmBalanceStep >= 2 )
    {
        MassBalanceResiduals( pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C );
        double res = ResidualMetric();
        int kept = 0;
        balance_sparse_refresh( pm );
        for( int pass = 0; pass < 5 && res > 1.; pass++ )
        {
            WeightMultipliers( true );
            const long int Nr = pm.NR;
            std::vector<double> rr( (size_t)Nr ), dd( (size_t)pm.L, 0. ), yKeep( pm.Y, pm.Y + pm.L );
            for( long int ii = 0; ii < Nr; ii++ ) rr[(size_t)ii] = pm.C[ii];
            if( !balance_correction_qr( pm, pm.Y, Nr, rr, dd, hDrop, false ) ) break;
            const double sf = balance_correction_step( pm, pm.Y, dd );
            if( !( sf > 0. ) ) break;
            for( J = 0; J < pm.L; J++ ) pm.Y[J] += sf * dd[(size_t)J];
            MassBalanceResiduals( pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C );
            const double resNew = ResidualMetric();
            if( !( resNew < res ) )
            {   std::copy( yKeep.begin(), yKeep.end(), pm.Y ); MassBalanceResiduals( pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C ); break; }
            res = resNew;
            s_mbrQrSteps++;
            kept++;
        }
        // The repair met the balance test: finish as a converged refinement.
        if( kept > 0 && res <= 1. )
        {
            for( j=0; j< pm.L; j++ )
                pm.X[j] = pm.Y[j];
            TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
            if( pm.PD == 2 )
                CalculateActivityCoefficients( LINK_UX_MODE);
            iRet = 0;   // a converged repair is a success, whatever an earlier step reported
            native_trace_decide( "mbr-qr-finish-ok from=%ld", (long)WhereCalledFrom );
            native_trace_mbr_exit( pm, pa_p, "converged_repair", WhereCalledFrom, pa_p->DP, iRet, trRestored );
            return iRet;
        }
    }
   if( pa_p->DW && ( WhereCalledFrom == 0L || pm.pNP ) )  // Now controlled by DW flag
   {  // Strict mode of mass balance control
       iRet = 2;
       std::string buf = "(MBR("+std::to_string(WhereCalledFrom)+")) ";
       if( IT1 >= pa_p->DP )
           buf += "Maximum allowed number of MBR iterations (" + std::to_string(pa_p->DP) +
                  ") exceeded. Try: pa_DT (GEMS: Pa_DPV[2]) = -6 or lower for trace elements, or check the species stoichiometry.";
       else
       {   // the refinement stopped early: name the element that is furthest outside its balance limit
           MassBalanceResiduals( pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C );
           long int iw = 0;
           bool absLim = false;
           double ratio = 0.;
           ResidualMetric( &iw, &absLim, &ratio );
           const std::string icName = trace_safe_name( char_array_to_string( pm.SB[iw], MAXICNAME ) );
           // Name the setting that made this element's limit, and suggest a value larger than the current one.
           const long int dt = std::labs( (long int)pa_p->DT );
           if( absLim && dt >= 2 )
           {
               buf += fmt::format( "No further improvement after {} of {} MBR iterations. The balance of {} is {:.3g} times outside its absolute limit (pa_DT = {}). ",
                                   IT1, pa_p->DP, icName, ratio, (long)pa_p->DT );
               buf += fmt::format( "Try: a larger absolute limit, for example pa_DT (GEMS: Pa_DPV[2]) = -{}, or check the species limits and stoichiometry.", dt - 1 );
           }
           else
           {
               const double dhbTry = std::max( 1e-13, 10. * pa_p->DHB );
               buf += fmt::format( "No further improvement after {} of {} MBR iterations. The balance of {} is {:.3g} times outside its limit (pa_DHB = {:.1e}). ",
                                   IT1, pa_p->DP, icName, ratio, pa_p->DHB );
               buf += ratio < 100. ? fmt::format( "Try: a larger pa_DHB (GEMS: Pa_DHB), for example {:.0e}; the limit can be below the rounding error.", dhbTry )
                                   : fmt::format( "Try: check the species limits and stoichiometry, or a larger pa_DHB (GEMS: Pa_DHB), for example {:.0e}.", dhbTry );
           }
       }
       setErrorMessage( 4, "E04IPM: Mass Balance Refinement: ", buf.c_str());
       native_trace_mbr_exit( pm, pa_p, "budget_strict", WhereCalledFrom, IT1, iRet, trRestored );
       return iRet; // no MBR() solution
   }
   // very experimental - updating activity coefficients after MBR()
   for( j=0; j< pm.L; j++ )
         pm.X[j] = pm.Y[j];
   TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
              //        if( pa->p.PC == 2 )
              //           XmaxSAT_IPM2_reset();  // Reset upper limits for surface species
   if( pm.PD == 2 /* && pm.Lads==0 */ )
   {
   //        CalculateConcentrations( pm.X, pm.XF, pm.XFA );
         CalculateActivityCoefficients( LINK_UX_MODE);
   }
   native_trace_mbr_exit( pm, pa_p, "nonideal_lenient", WhereCalledFrom, pa_p->DP, iRet, trRestored );
   return iRet;   // inaccurate MBR() solution
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of chemical equilibrium using the Interior Points
///  Method algorithm (see Karpov et al., 1997, p. 785-786)
///  GEM IPM
/// \return  0, if converged;
///          1, in the case of R matrix degeneration
///          2, (more than max iteration) - no convergence
///              or user's interruption
///          3, CalculateActivityCoefficients() returns bad (non-zero) status
///          4, Mass balance broken  in DualTH (Mol_u)
///          5, Divergence in dual solution u vector has been detected
//
long int TMultiBase::InteriorPointsMethod( long int &status/*, long int rLoop*/ )
{
    bool StatusDivg;
    long int N, IT1,J,Z,iRet,i,  nDivIC;
    double LM=0., LM1=1., FX1,    DivTol;
    // Noise-stall accept, pa_IpmStallWindow (see the field in ms_multi.h). All signals are
    // required, and none references pa_DK; each alone is unsafe.
    const long int kIpmStallMaxW = 200;
    const double kIpmStallFXTol   = 1.e-9;  // energy flat over the window
    const double kIpmStallCompTol = 1.e-6;  // sumX and maxX flat over the window
    const double kIpmStallSpRel   = 1.e-3;  // every species flat RELATIVE TO ITSELF,
    const double kIpmStallSpNegl  = 1.e-9;  //   unless it is this small a share of the total
    const double kIpmStallIncLo   = 0.35;   // PCI increases on 35-65 % of steps,
    const double kIpmStallIncHi   = 0.65;   //   i.e. it is bouncing, not moving
    std::vector<double> stW_pci, stW_fx, stW_sum, stW_max;
    std::vector<double> npBest;   // pa_IpmNoProgress: lowest energy so far, per iteration
    // One row of pm.X[] per iteration, held in a ring buffer.
    std::vector<double> stW_xf;
    long int stW_n = 0, stW_head = 0;
    const BASE_PARAM *pa_p = base_param();
    ipmKktRescues = 0;
    s_ipmKktFallbacks = 0;
    s_ipmQrSortPivot = 0;
    s_ipmQrGivens = 0; s_ipmQrGivensFallback = 0;
    s_ipmFullSteps = 0; s_ipmTailJumps = 0;
    s_ipmTraceSolidW = 0; s_ipmTswLate = false; s_ipmTswLateIts = 0;
    s_ipmFullRunPCI = -1.;
    s_ipmFullRunN = 0;
    s_ipmFullOff = false;
    s_ipmKktNormal = 0;
    // pa_IpmBalanceStep and pa_IpmJumpAhead for this call.
    s_feasKeep = pa_p->IpmBalanceStep > 0;
    if( s_feasKeep ) balance_sparse_refresh( pm );
    s_balTried = s_balKept = s_balShort = 0;
    s_balTraceIC = 0;
    s_balElemCut = 0;
    s_mbrQrSteps = 0;
    native_trace_decide( "balancestep mode=%ld jumpahead=%ld", (long)pa_p->IpmBalanceStep, (long)pa_p->IpmJumpAhead );
    // pa_PhaseSmoothing: say once per call which damping rule the non-ideal phases get.
    if( pm.FIs > 0 && pm.sMod )
    {
        long int nNonIdeal = 0;
        for( long int k = 0; k < pm.FIs; k++ )
            if( pm.sMod[k][SGM_MODE] != SM_IDEAL && pm.PHC[k] != PH_AQUEL ) nNonIdeal++;
        if( nNonIdeal > 0 )
        {
            native_trace_decide( "phasesmoothing mode=%ld nonideal=%ld ag=%g dgc=%g phasemin=%g aqmin=%g",
                                 (long)pa_p->PhaseSmoothing, nNonIdeal, pa_p->AG, pa_p->DGC,
                                 pa_p->PhaseSmoothingMin, pa_p->AqSmoothingMin );
            native_trace_decide( "phasesmoothing-near criterion=%g flips=%ld", pa_p->PhaseSmoothingNear, (long)pa_p->PhaseSmoothingFlips );
            ipm_logger->debug( "IPM solver: chemical potential terms are smoothed from a change of {:g} (mixed phases), {:g} (aqueous)",
                               pa_p->PhaseSmoothingMin, pa_p->AqSmoothingMin );
            ipm_logger->debug( "IPM solver: the mixed-phase limit acts below criterion {:g}, after {} sign flips in a row",
                               pa_p->PhaseSmoothingNear, pa_p->PhaseSmoothingFlips );
        }
    }

    status = 0;
    if( pm.FIs )
      for( J=0; J<pm.Ls; J++ )
            pm.lnGmo[J] = pm.lnGam[J];

    pm.FX=GX( LM  );  // calculation of G(x)

    if( pm.FIs ) // multicomponent phases are present
      for(Z=0; Z<pm.FIs; Z++)
        pm.YFA[Z]=pm.XFA[Z];

//----------------------------------------------------------------------------
//  Main loop of IPM iterations
    for( IT1 = 0; IT1 < pa_p->IIM; IT1++, pm.IT++, pm.ITG++ )
    {
        StatusDivg = false;
        pm.NR=pm.N;
        if( pm.LO ) // water-solvent is present
        {
            if( pm.YF[0]<pm.DSM && pm.Y[pm.LO]< pm.XwMinM )  // fixed 30.08.2009 DK
                pm.NR=pm.N-1;
        }
        N = pm.NR;

#ifdef GEMITERTRACE
to_text_file( "MultiDumpDC1.txt" );   // Debugging
#endif

        PrimalChemicalPotentials( pm.F, pm.Y, pm.YF, pm.YFA );

        // Saving previous content of the U vector to Uc vector
        if( pm.PCI <= pm.DXM * 10. ) // only at low enough Dikin criterion values
        {
           for(J=0;J<pm.N;J++)
              pm.Uc[J][0] = !uFree_.empty() && uDetermined_.size() == (size_t)pm.N ? uDetermined_[(size_t)J] : pm.U[J];
        }
        // Setting weight multipliers for DC
        WeightMultipliers( false );

        // Making and solving the R matrix of IPM linearized equations
        iRet = MakeAndSolveSystemOfLinearEquations( N, false );
        if( iRet == 1 )
        {
            setErrorMessage( 7, "E07IPM: IPM Main Descent: ",
   " Degeneration in R matrix (fault in the linearized system solver).\n"
   " It is not possible to obtain a valid GEM IPM solution.\n"
   " Try: check the system for duplicate species or elements that no species contains.\n" );
          return 1;
        }

   if( !nCNud && base_param()->PLLG )   // disabled if PLLG = 0
   { // Experimental - added 06.05.2011 by DK
      Increment_uDD( pm.ITG, uDDtrace );
//   DivTol = pow( 10., -fabs( (double)TProfil::pm->pa.p.PLLG ) );
      DivTol = (double)base_param()->PLLG;
      if( fabs(DivTol) >= 30000. )
          DivTol = 1e6;  // this is to allow complete tracing in the case of divergence
//      if( pm.ITG )
//          DivTol /= pm.ITG;
//       DivTol -= log(pm.ITG);
//      if( DivTol < 0.3 )
//          DivTol = 0.3;
      // Checking the dual solution for divergence
      if(DivTol < 0. )
         nDivIC = Check_uDD( 0, -DivTol, uDDtrace );
      else
         nDivIC = Check_uDD( 1, DivTol, uDDtrace );

      if( nDivIC )
      { // Printing error message
        char buf[512];
          memset(buf, '\0', 512);
        StatusDivg = true;
        sprintf( buf, "Divergence in dual solution approximation (u) \n at IPM iteration %ld with gen.tolerance %g "
             "for %ld ICs:   %-6.5s", pm.ITG, DivTol, nDivIC, pm.SB[ICNud[0]] );
        setErrorMessage( 14, "W14IPM: IPM Main Descent:", buf);
        for( Z =1; Z<nCNud; Z++ ) {
            addErrorMessage((std::string(" ")+name_for_message(pm.SB[ICNud[Z]],6)).c_str());
        }
      }
   }

// Got the dual solution u vector - calculating the Dikin's Criterion of IPM convergence
   pm.PCI = DikinsCriterion( N, false );

#ifdef GEMITERTRACE
to_text_file( "MultiDumpDC.txt" );   // Debugging
#endif

       if( StatusDivg )
           return 5L;

       // Initial estimate of IPM descent step size LM
       LM = StepSizeEstimate( false );
       if( IT1 == 0 && MolalEnergyOn() )
       {
           native_trace_decide( "ipmmolalenergy phase=%s stopfactor=0.1", char_array_to_string( pm.SF[0] + MAXSYMB, MAXPHNAME ).c_str() );
           ipm_logger->debug( "IPM solver: the step-length search uses the Gibbs energy of the molality scale" );
       }
       // pa_IpmFullStep: near the solution the energies compared by the step-length search differ only by
       // rounding, so the search picks a random length. Take the full step instead, but only when no amount
       // limits it; a limited step keeps the search, so a trace phase is not pushed towards zero.
       // Ten full steps that cut the criterion by less than 20 % are too short here; the search returns for this call.
       if( s_ipmFullRunN >= 10 && !s_ipmFullOff )
       {
           if( pm.PCI > 0.8 * s_ipmFullRunPCI )
           {
               s_ipmFullOff = true;
               native_trace_decide( "ipmfullstep-off it=%ld pci=%.3e start=%.3e lm=%.3e", (long)IT1, pm.PCI, s_ipmFullRunPCI, LM );
               ipm_logger->debug( "IPM solver: full steps stopped at iteration {} (criterion {:g}, {:g} ten steps before)", IT1, pm.PCI, s_ipmFullRunPCI );
           }
           s_ipmFullRunN = 0;
       }
       bool fullStep = pa_p->IpmFullStep > 0. && !s_ipmFullOff && pm.PCI < pa_p->IpmFullStep && LM >= 1.;
       // The step length is bounded at the lower limits, which may be below pa_DcMin; an amount pushed below
       // pa_DcMin would be set to zero without an energy check, so such a step keeps the search.
       for( long int j = 0; fullStep && j < pm.L; j++ )
           if( pm.Y[j] > pm.DcMinM && pm.Y[j] + pm.MU[j] < pm.DcMinM )
               fullStep = false;
       if( !fullStep ) s_ipmFullRunN = 0;
       else if( s_ipmFullRunN++ == 0 ) s_ipmFullRunPCI = pm.PCI;
       if( fullStep )
       {
           LM1 = 1.;
           if( s_ipmFullSteps++ == 0 )
           {
               native_trace_decide( "ipmfullstep it=%ld pci=%.3e lm=%.3e", (long)IT1, pm.PCI, LM );
               ipm_logger->debug( "IPM solver: full steps from iteration {} (criterion {:g} below pa_IpmFullStep)", IT1, pm.PCI );
           }
       }
       else
           LM1 = OptimizeStepSize( LM ); // Finding an optimal value of the descent step size
       FX1 = GX( LM1 ); // Calculation of the total Gibbs energy of the system G(X)
                          // and copying of Y, YF vectors into X,XF, respectively.
       // A jump at the end of a solve makes the small balance error of the step longer too. The balance step below repairs it;
       // if it does not, the ordinary step comes back.
       double tailLM = -1., tailMb = 0.;   // the ordinary step length and its balance error, while a jump waits for that check
       // pa_IpmJumpAhead: when two successive steps point the same way and shrink at a steady ratio r,
       // try the step times 1/(1-r) and keep it only if G falls.
       // Value 2: only while the full steps of pa_IpmFullStep run. There the energy is flat within rounding, and one small
       // amount can move by a few percent per step for a hundred steps; an energy that is equal within rounding is accepted.
       {
           static thread_local std::vector<double> exD0;
           static thread_local double exR0 = -1., exC0 = 0.;
           const bool tailOnly = pa_p->IpmJumpAhead == 2;
           if( tailOnly && !fullStep ) exD0.clear();   // the history starts with the full steps
           if( pa_p->IpmJumpAhead > 0 && !( tailOnly && !fullStep ) )
           {
               const size_t Ls = (size_t)pm.L;
               if( IT1 == 0 ) { exD0.assign( Ls, 0. ); exR0 = -1.; exC0 = 0.; }
               std::vector<double> d( Ls );
               double dd = 0., d0d0 = 0., dd0 = 0.;
               // At the end of a solve the steps are compared relative to the amounts, as the criterion does: the rounding of
               // a large amount would hide the steady change of a small one.
               for( size_t j = 0; j < Ls; j++ )
               {   d[j] = LM1 * pm.MU[j]; if( tailOnly ) d[j] /= std::sqrt( std::max( pm.Y[j], 1e-30 ) ); dd += d[j]*d[j];
                   if( exD0.size() == Ls ) { d0d0 += exD0[j]*exD0[j]; dd0 += d[j]*exD0[j]; } }
               const double cs = ( dd > 0. && d0d0 > 0. ) ? dd0 / sqrt( dd * d0d0 ) : 0.;
               const double r = d0d0 > 0. ? dd0 / d0d0 : -1.;
               bool fired = false;
               if( cs > 0.99 && exC0 > 0.99 && r > 0. && exR0 > 0.
                   && std::max( r, exR0 ) < 1.0001 && std::min( r, exR0 ) >= 0.5 )
               {
                   const double g = 1. / ( 1. - std::min( std::min( r, exR0 ), 0.9999 ) );
                   if( g <= 1000. )
                   {
                       const double LMx = std::min( g * LM1, 0.95 * LM );
                       if( LMx > LM1 * 1.01 )
                       {
                           // A lower G can also come from a step that loses mass, so the jump must not
                           // leave the mass balance worse than its tolerance or than before.
                           long int ji1, ji2; double jr1, ja1; native_trace_mb_of( pm, pm.X, ji1, jr1, ji2, ja1 );
                           const double FXx = GX( LMx );
                           long int ji3, ji4; double jr2, ja2; native_trace_mb_of( pm, pm.X, ji3, jr2, ji4, ja2 );
                           const bool lower = FXx < FX1 || ( tailOnly && FXx <= FX1 + 1e-13 * std::fabs( FX1 ) );
                           const bool repair = tailOnly && pa_p->IpmBalanceStep >= 2 && s_feasKeep && jr2 <= 1e4;
                           if( lower && ( jr2 <= std::max( jr1, 1. ) || repair ) )
                           {
                               if( repair ) { tailLM = LM1; tailMb = std::max( jr1, 1. ); }
                               FX1 = FXx; LM1 = LMx; fired = true;
                               if( tailOnly && s_ipmTailJumps++ == 0 )
                               {
                                   native_trace_decide( "ipmtailjump it=%ld pci=%.3e ratio=%.4f factor=%.3g", (long)IT1, pm.PCI, std::min( r, exR0 ), g );
                                   ipm_logger->debug( "IPM solver: steps with a steady ratio at iteration {}; a step {:.3g} times as long", IT1, g );
                               }
                           }
                           else FX1 = GX( LM1 );
                       }
                   }
               }
               // After a jump the history restarts.
               if( fired ) { exD0.assign( Ls, 0. ); exR0 = -1.; exC0 = 0.; }
               else { exD0 = d; exR0 = r; exC0 = cs; }
           }
       }
       // pa_IpmBalanceStep: add the step part that restores the mass balance, scaled on its own:
       // factor 1, or less so that no amount leaves its limits.
       // Up to three passes with the same factor (iterative refinement); a pass that does not shrink the
       // worst residual relative to b is undone and ends the loop.
       // Mode 1 uses the factor kept from the step's own linear system; mode 2 makes its own factor.
       const bool balOwnQr = pa_p->IpmBalanceStep >= 2;
       int balKeptNow = 0;
       // The residual of the current amounts; a kept pass gives the residual of the next one.
       std::vector<double> balR;
       double balRel = -1.;
       for( int feasPass = 0; feasPass < 3 && s_feasKeep && ( balOwnQr || ( s_feasOk && s_feasN == N ) ); feasPass++ )
       {
           const BalanceSparseA& sa = balance_sparse( pm );
           if( balRel < 0. ) balRel = balance_residual( pm, sa, pm.X, balR );
           const double frBefore = balRel;
           // Mode 3: as mode 2, but only when the step left the balance outside its own tolerance.
           if( pa_p->IpmBalanceStep >= 3 && !( frBefore > 1. ) ) break;
           std::vector<double> xKeep( pm.X, pm.X + pm.L );
           std::vector<double> r( balR.begin(), balR.begin() + N ), d( (size_t)pm.L, 0. );
           if( balOwnQr )
           {
               if( !balance_correction_qr( pm, pm.X, N, r, d ) ) break;
           }
           else
           {
               // S P = Q R gives A W A^T = P R^T R P^T, so v = P R^-1 R^-T P^T r and d = W A^T v.
               std::vector<double> w( (size_t)N ), y( (size_t)N ), z( (size_t)N ), v( (size_t)N );
               for( long int c = 0; c < N; c++ ) w[(size_t)c] = r[(size_t)s_feasPerm[(size_t)c]];
               const double* R = s_feasR.data();
               bool ok = true;
               for( long int k = 0; k < N && ok; k++ )
               {   double t = w[(size_t)k];
                   for( long int i = 0; i < k; i++ ) t -= R[i*N + k] * y[(size_t)i];
                   if( !( fabs( R[k*N + k] ) > 0. ) ) ok = false; else y[(size_t)k] = t / R[k*N + k]; }
               for( long int k = N - 1; k >= 0 && ok; k-- )
               {   double t = y[(size_t)k];
                   for( long int c = k + 1; c < N; c++ ) t -= R[k*N + c] * z[(size_t)c];
                   z[(size_t)k] = t / R[k*N + k]; }
               for( long int c = 0; c < N && ok; c++ ) v[(size_t)s_feasPerm[(size_t)c]] = z[(size_t)c];
               for( long int c = 0; c < N && ok; c++ ) ok = std::isfinite( v[(size_t)c] );
               if( !ok ) break;
               for( long int j = 0; j < pm.L; j++ )
               {   if( !( pm.X[j] > min( pm.lowPosNum, pm.DcMinM ) ) || pm.W[j] <= 0. ) continue;
                   double c = 0.;
                   for( long int i = 0; i < N; i++ ) c += pm.A[i + j*pm.N] * v[(size_t)i];
                   d[(size_t)j] = pm.W[j] * c; }
           }
           const double sf = balance_correction_step( pm, pm.X, d );
           s_balTried++;
           if( sf < 1. ) s_balShort++;
           if( !( sf > 0. ) ) break;
           for( long int j = 0; j < pm.L; j++ ) pm.X[j] += sf * d[(size_t)j];
           const double frAfter = balance_residual( pm, sa, pm.X, balR );
           balRel = frAfter;
           if( !( frAfter < frBefore ) )
           {   std::copy( xKeep.begin(), xKeep.end(), pm.X ); TotalPhasesAmounts( pm.X, pm.XF, pm.XFA ); break; }
           s_balKept++;
           balKeptNow++;
           TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
       }
       if( tailLM > 0. )
       {
           const BalanceSparseA& sa = balance_sparse( pm );
           if( balRel < 0. ) balRel = balance_residual( pm, sa, pm.X, balR );
           if( !( balRel <= tailMb ) )
           {
               native_trace_decide( "ipmtailjump-back it=%ld mb=%.3e", (long)IT1, balRel );
               LM1 = tailLM; FX1 = GX( LM1 ); balKeptNow = 0;
           }
       }
       // A kept correction changed the amounts, so the energy is that of the corrected amounts, on the scale of the step.
       pm.FX = balKeptNow > 0 ? GXofXLastScale() : FX1;
       // temporary
       for(i=4; i>0; i-- )
            pm.logCDvalues[i] = pm.logCDvalues[i-1];
       pm.logCDvalues[0] = log( pm.PCI );  // updating CD sampler array

       if( pm.PHC[0] == PH_AQUEL && ( pm.XF[0] < pm.DSM ||
            pm.X[pm.LO] <= pm.XwMinM ))    // fixed 28.04.2010 DK
       {
           pm.XF[0] = 0.;  // elimination of aqueous phase if too little amount
           pm.XFA[0] = 0.;
       }

       // Main IPM iteration done
       // Main calculation of activity coefficients
        if( pm.PD >= 2 )
        {   // Only the values that the solution models use are computed here.
            ConcLeanScope lean;
            status = CalculateActivityCoefficients( LINK_UX_MODE );
        }

if( pm.pNP && status ) // && rLoop < 0  )
{
        setErrorMessage( 18, "E18IPM: IPM Main Descent", "Bad CalculateActivityCoefficients() status in SIA mode");
	return 3L;
}

// STEPWISE (6)  Stop point at IPM() main iteration
STEP_POINT( "IPM Iteration" );

        // Per-iteration descent record, GEMS3K_IPM_PROBE=<path> (PCI, FX, mass-balance columns).
        // Shows when the Dikin criterion has become noise around DXM while the composition has
        // settled. Cost when unset: one null test. O(N*L) per iteration when set.
        if( FILE* ipf = ipm_probe_file() )
        {
            double sumX = 0., minX = 1e300, maxX = 0.;
            for( long int jj = 0; jj < pm.L; jj++ )
            {
                sumX += pm.X[jj];
                if( pm.X[jj] > maxX ) maxX = pm.X[jj];
                if( pm.X[jj] > 0. && pm.X[jj] < minX ) minX = pm.X[jj];
            }
            // Mass-balance residual of the current primal pm.X, normalised so that mbRel > 1
            // means "fails the per-IC test MBR applies" (a physical tolerance, pa_DHB).
            long int iRel, iAbs; double mbRel, mbAbs;
            native_trace_mb_of( pm, pm.X, iRel, mbRel, iAbs, mbAbs );
            fprintf( ipf, "IPMIT %ld PCI=%.10e DXM=%.6e LM=%.10e LM1=%.10e FX=%.14e"
                          " NR=%ld sumX=%.10e minX=%.6e maxX=%.10e mbRel=%.6e\n",
                     (long)IT1, pm.PCI, pm.DXM, LM, LM1, pm.FX,
                     (long)N, sumX, minX, maxX, mbRel );
            fflush( ipf );
        }

        // pa_IpmMolalEnergy: the steps are long, so the test is 10 times tighter; otherwise the end point depends on the last digits
        if( pm.PCI <= pm.DXM * ( MolalEnergyOn() ? 0.1 : 1. ) )  // Dikin criterion satisfied - converged!
        {
            // pa_IpmTraceSolidStop: a present pure solid that still tends to grow must reach SI = 0 whatever its amount.
            // The amount-weighted test cannot see a trace solid, yet a trace solid can set a buffer (pH, Eh).
            // At most kTsLateCap more iterations; then the finish after the solve decides.
            const double kTsTol = pa_p->IpmTraceSolidStop;
            const long int kTsLateCap = 50;
            bool more = false;
            if( kTsTol > 0. && pa_p->IpmTraceSolidWeight > 0. && s_ipmTswLateIts < kTsLateCap )
            {
                long int kW = -1; double siW = 0.;
                for( long int k = 0, jb = 0; k < pm.FI; jb += pm.L1[k], k++ )
                {
                    const char ph = pm.PHC[k];
                    if( pm.L1[k] != 1 || ph == PH_AQUEL || ph == PH_GASMIX || ph == PH_FLUID || ph == PH_PLASMA ) continue;
                    if( !( pm.Y[jb] > pm.DcMinM ) || pm.RLC[jb] == UPPER_LIM || !( pm.W[jb] > 0. ) ) continue;
                    if( pm.DUL[jb] - pm.Y[jb] <= pa_p->DKIN ) continue;   // held at its upper limit: it may stay supersaturated
                    if( pure_solid_has_present_twin( pm, jb ) ) continue;   // competes with a solution member, as in the weight
                    const double si = pm.MU[jb] / pm.W[jb] / lg_to_ln;   // unweighted: log10 of the saturation ratio
                    if( si > siW ) { siW = si; kW = k; }
                }
                if( kW >= 0 && siW > kTsTol )
                {
                    more = true;
                    if( !s_ipmTswLate )
                    {
                        native_trace_decide( "tracesolidstop it=%ld phase=%s si=%.3e tol=%.1e", (long)IT1,
                                             char_array_to_string( pm.SF[kW] + MAXSYMB, MAXPHNAME ).c_str(), siW, kTsTol );
                        ipm_logger->debug( "IPM solver: the trace solid {} is supersaturated (log SI {:g}); the solve goes on",
                                           char_array_to_string( pm.SF[kW] + MAXSYMB, MAXPHNAME ), siW );
                    }
                    s_ipmTswLate = true; s_ipmTswLateIts++;
                }
            }
            if( !more )
                goto CONVERGED;
        }
        if( pa_p->IpmStallWindow > 0 )
        {
            const long int W = std::min( (long int)pa_p->IpmStallWindow, kIpmStallMaxW );
            double sX = 0., xX = 0.;
            for( long int jj = 0; jj < pm.L; jj++ )
            {   sX += pm.X[jj];  if( pm.X[jj] > xX ) xX = pm.X[jj];  }
            stW_pci.push_back( pm.PCI ); stW_fx.push_back( pm.FX );
            stW_sum.push_back( sX );     stW_max.push_back( xX );
            if( (long int)stW_pci.size() > W + 1 )
            {   stW_pci.erase( stW_pci.begin() ); stW_fx.erase( stW_fx.begin() );
                stW_sum.erase( stW_sum.begin() ); stW_max.erase( stW_max.begin() ); }
            // Per-species history, from the same pm.X the scalars above are taken from.
            const size_t nR = (size_t)W + 1, nSp = (size_t)pm.L;
            if( stW_xf.size() != nR * nSp )
            {   stW_xf.assign( nR * nSp, 0. );  stW_n = 0;  stW_head = 0; }
            for( size_t k = 0; k < nSp; k++ )
                stW_xf[ (size_t)stW_head * nSp + k ] = pm.X[k];
            stW_head = (long int)( ( (size_t)stW_head + 1 ) % nR );
            if( (size_t)stW_n < nR ) stW_n++;
            if( (long int)stW_pci.size() == W + 1 )
            {
                auto spreadOK = []( const std::vector<double>& v, double tol ) -> bool
                {   double lo = v[0], hi = v[0];
                    for( size_t q = 1; q < v.size(); q++ )
                    {   if( v[q] < lo ) lo = v[q];  if( v[q] > hi ) hi = v[q]; }
                    const double ref = fabs( v.back() );
                    return ref > 0. ? ( hi - lo ) <= tol * ref : ( hi - lo ) == 0.;
                };
                long int up = 0;
                for( size_t q = 1; q < stW_pci.size(); q++ )
                    if( stW_pci[q] > stW_pci[q-1] ) up++;
                const double inc = (double)up / (double)( stW_pci.size() - 1 );
                // Every species amount flat, under both normalisers: the aggregate sumX/maxX
                // pair is blind to a redistribution at nearly constant total (between phases,
                // or between end-members of one solid solution). One clause catches large
                // absolute motion in a big species, the other large relative motion in a small
                // one. O(L) amortised: the scan bails on the first species still moving.
                bool xFlat = ( (size_t)stW_n == nR );
                if( xFlat )
                {
                    const size_t nw = ( (size_t)stW_head + nR - 1 ) % nR;  // newest row
                    double tot = 0.;
                    for( size_t k = 0; k < nSp; k++ ) tot += stW_xf[ nw * nSp + k ];
                    xFlat = ( tot > 0. );
                    const double negl = kIpmStallSpNegl * tot;
                    for( size_t k = 0; k < nSp && xFlat; k++ )
                    {
                        double lo = stW_xf[k], hi = stW_xf[k];
                        for( size_t q = 1; q < nR; q++ )
                        {   const double v = stW_xf[ q * nSp + k ];
                            if( v < lo ) lo = v;   if( v > hi ) hi = v; }
                        // Second clause: relative to the species' own largest amount over the
                        // window (not the newest value, or a vanishing species would exempt
                        // itself); species below kIpmStallSpNegl of the total are exempt.
                        if( ( hi - lo ) > kIpmStallCompTol * tot ) xFlat = false;
                        else if( hi > negl && ( hi - lo ) > kIpmStallSpRel * hi ) xFlat = false;
                    }
                }
                if( xFlat
                 && spreadOK( stW_fx,  kIpmStallFXTol )
                 && spreadOK( stW_sum, kIpmStallCompTol )
                 && spreadOK( stW_max, kIpmStallCompTol )
                 && inc >= kIpmStallIncLo && inc <= kIpmStallIncHi )
                    goto CONVERGED;   // the criterion is noise; the state is not moving
            }
        }
        // pa_IpmNoProgress: once the lowest energy has not improved over the window, stop as at the iteration limit;
        // the caller then lets the Optima finish take over. Armed only where that finish follows.
        if( g_ipmNoProgArmed && pa_p->IpmNoProgress > 0 )
        {
            long int w = pa_p->IpmNoProgress;
            if( IT1 == 0 ) npBest.clear();
            npBest.push_back( npBest.empty() ? pm.FX : std::min( npBest.back(), pm.FX ) );
            const long int n = (long int)npBest.size();
            // pa_IpmNoProgressNoSS: a shorter wait while no solid solution is present (the Optima finish is then cheap)
            int ssPresent = -1;
            const long int ws = pa_p->IpmNoProgressNoSS;
            if( ws > 0 && ws < w && n > ws )
            {
                ssPresent = 0;
                for( long int k = 0; k < pm.FIs && !ssPresent; k++ )
                    if( pm.L1[k] > 1 && ( pm.PHC[k] == PH_SINCOND || pm.PHC[k] == PH_SINDIS )
                        && pm.XF[k] > pm.DSM )
                        ssPresent = 1;
                if( !ssPresent ) w = ws;
            }
            if( n > w && npBest[(size_t)( n - 1 )] >= npBest[(size_t)( n - 1 - w )] - 1e-10 * std::fabs( pm.FX ) )
            {
                g_ipmNoProgFired = true;
                native_trace_decide( "ipmnoprog it=%ld window=%ld ss=%d fx=%.12e", (long)IT1, (long)w, ssPresent, npBest.back() );
                ipm_logger->debug( "Native solver: no progress over {} iterations at iteration {}; handing over to the Optima finish", w, IT1 );
                break;
            }
        }
        if( nCNud > 0L && (IT1 >= cnr-2 && IT1 >= 2 ) )  // finish here because u vector diverges at further IPM iterations
            goto CONDITIONALLY_CONVERGED;
        // Restoring vectors Y and YF from X and XF for the next IPM iteration
        Restore_Y_YF_Vectors();
    } // end of the main IPM cycle
    // DXM was not reached in IPM iterations
    setErrorMessage( 6, "E06IPM: IPM Main Descent: " ,
            "IPM convergence criterion tolerance (pa_DK, GEMS: Pa_DK) could not be reached"
    		" (more than pa_IIM iterations done, GEMS: Pa_IIM).\n"
            " Try: raise pa_IIM (default 7000, at most 32767), or increase pa_DK (default 1e-6) a little.\n" );
    return 2L;  // bad convergence - too many IPM iterations or deterioration of dual solution!
//----------------------------------------------------------------------------
CONVERGED:
// if( !StatusDivg )
   pm.PCI = pm.DXM * 0.999999; // temporary - for smoothing
  return 0L;
CONDITIONALLY_CONVERGED:
   pm.PZ = 5; // Evtl. do something to reconfigure or circumvent PSSC()
  return 0L;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of mass-balance residuals in GEM IPM CSD.
/// \param   N - number of IC in IPM problem
/// \param   L -   number of DC in IPM problem
/// \param   A - DC stoichiometry matrix (LxN)
/// \param   Y - moles  DC quantities in IPM solution (L)
/// \param   B - Input bulk chem. compos. (N)
/// \param   C - mass balance residuals (N)
void TMultiBase::MassBalanceResiduals( long int N, long int L, double *A, double *Y,
                                   double *B, double *C )
{
    long int ii, jj, i;
    for(ii=0;ii<N;ii++)
        C[ii]=B[ii];
    for(jj=0;jj<L;jj++)
     for( i=arrL[jj]; i<arrL[jj+1]; i++ )
     {  ii = arrAN[i];
         C[ii]-=(*(A+jj*N+ii))*Y[jj];
     }

    if(ipm_logger->should_log(spdlog::level::trace)) {
        ipm_logger->trace("MassBalanceResiduals {}", to_string(C, N));
    }
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Diagnostics for a severe break of mass balance (abs.moles)
/// after GEM IPM PhaseSelect(). When pm.X is passed as parameter
/// \return -1 (Ok) or index of the first IC for which the balance is broken
long int
TMultiBase::CheckMassBalanceResiduals(double *Y )
{
    double cutoff;
    long int iRet = -1L;
    std::string buf;

    cutoff = min( pm.DHBM * 1e10, 1e-2 );  // 11.05.2010 DK
    MassBalanceResiduals( pm.N, pm.L, pm.A, Y, pm.B, pm.C);

    for(long int i=0; i<(pm.N - pm.E); i++)
    {
        if( fabs( pm.C[i] ) < cutoff )
            continue;
        if( iRet < 0  )
        {
            iRet = i;  // Error state is activated
            buf = "Mass balance is broken on iteration %ld  for ICs %-3.3s";
            buf +=  std::to_string(pm.ITG)+"  for ICs ";
            buf +=  name_for_message(pm.SB[i],3);
            setErrorMessage( 2, "E02IPM: PSSC(): ", buf.c_str());
        }
        else
        {
            addErrorMessage((std::string(", ")+name_for_message(pm.SB[i],3)).c_str());
        }
    } // i
    return iRet;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Interior Points Method
/// subroutine for unconditional optimization of the descent step length
/// on the interval 0 to LM.
/// uses the "Golden Section" algorithm
/// Formerly called LMD()
/// \return optimal value of LM which provides the largest possible monotonous
/// decrease in G(X)
//
double TMultiBase::OptimizeStepSize( double LM )
{
    double A,B,C,LM1,LM2;
    double FX1,FX2;
    A=0.0;
    B=LM;
    if( LM<2. )
        C=.05*LM;
    else C=.1;
    // GEMS3K_EXP_LSBRENT=1 (test only, off): Brent's search (a parabola through three points, golden steps as fallback)
    // to the same interval width, with fewer energy evaluations. Off because it can make a HOP call very long (case-275).
    static const bool s_lsBrent = getenv( "GEMS3K_EXP_LSBRENT" ) && atoi( getenv( "GEMS3K_EXP_LSBRENT" ) ) == 1;
    if( s_lsBrent && B-A >= C )
        return StepSizeBrent( A, B, C );
    if( B-A<C)
        goto OCT;
    LM1=A+.382*(B-A);
    LM2=A+.618*(B-A);

    FX1= GX( LM1 );
    FX2= GX( LM2 );

SH1:
    if( fabs(FX1 - FX2) <= ( (fabs(FX1) < fabs(FX2) ? fabs(FX2) : fabs(FX1)) * 1e-13 ) )
          goto OCT; // Important fix of loss of IPM3 convergence (fix by Svitlana SD on 5.Mar.2020)
    if( FX1>FX2 )  // && fabs(FX1 - FX2) > ( (fabs(FX1) < fabs(FX2) ? fabs(FX2) : fabs(FX1)) * 1e-16 ))
        goto SH2;
    else goto SH3;
SH2:
    A=LM1;
    if( B-A<C)
        goto OCT;
    LM1=LM2;
    FX1=FX2;
    LM2=A+.618*(B-A);
    FX2=GX( LM2 );

    goto SH1;
SH3:
    B=LM2;
    if( B-A<C)
        goto OCT;
    LM2=LM1;
    FX2=FX1;
    LM1=A+.382*(B-A);
    FX1=GX( LM1 );
    goto SH1;
OCT:
    LM1=A+(B-A)/2;
    return(LM1);
}

/// Brent's minimisation of G(X) along the step on [A, B], stopped at an interval of width C (as the golden search).
/// Returns the point with the lowest G found.
double TMultiBase::StepSizeBrent( double A, double B, double C )
{
    const double cg = 0.381966011250105;   // golden section fraction
    double x = A + cg*( B - A ), w = x, v = x;
    double fx = GX( x ), fw = fx, fv = fx;
    double d = 0., e = 0.;
    for( int it = 0; it < 50; it++ )
    {
        const double xm = 0.5*( A + B );
        if( B - A < C )
            break;
        // the same flat test as the golden search: no further fall can be seen at this precision
        if( it > 1 && fabs( fw - fx ) <= std::max( fabs( fw ), fabs( fx ) ) * 1e-13 )
            break;
        bool golden = true;
        if( fabs( e ) > 1e-3*C )
        {   // parabola through x, w, v
            const double r = ( x - w )*( fx - fv ), q0 = ( x - v )*( fx - fw );
            double p = ( x - v )*q0 - ( x - w )*r, q = 2.*( q0 - r );
            if( q > 0. ) p = -p; else q = -q;
            const double etemp = e;
            e = d;
            if( fabs( p ) < fabs( 0.5*q*etemp ) && p > q*( A - x ) && p < q*( B - x ) )
            {
                d = p/q;
                const double u = x + d;
                if( u - A < 0.25*C || B - u < 0.25*C )
                    d = ( xm >= x ) ? 0.25*C : -0.25*C;
                golden = false;
            }
        }
        if( golden )
        {
            e = ( x >= xm ) ? A - x : B - x;
            d = cg*e;
        }
        const double u = ( fabs( d ) >= 0.25*C ) ? x + d : x + ( d > 0. ? 0.25*C : -0.25*C );
        const double fu = GX( u );
        if( fu <= fx )
        {
            if( u >= x ) A = x; else B = x;
            v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
        }
        else
        {
            if( u < x ) A = u; else B = u;
            if( fu <= fw || w == x ) { v = w; fv = fw; w = u; fw = fu; }
            else if( fu <= fv || v == x || v == w ) { v = u; fv = fu; }
        }
    }
    return x;
}

//===================================================================

/// Cleaning the unstable phase with index k >= 0 (if k < 0 only DC will be cleaned)
void TMultiBase::DC_ZeroOff( long int jStart, long int jEnd, long int k )
{
  if( k >=0 )
     pm.YF[k] = 0.;

  for(long int j=jStart; j<jEnd; j++ )
     pm.Y[j] =  0.0;
}

/// Inserting minor quantities of DC which were zeroed off by SolveSimplex().
/// Important for the automatic initial approximation with solution phases
///  (k = -1)  or inserting a solution phase after PhaseSelect() (k >= 0)
//
void TMultiBase::DC_RaiseZeroedOff( long int jStart, long int jEnd, long int k )
{
//  double sfactor = scalingFactor;
//  if( fabs( sfactor ) > 1. )   // can reach 30 at total moles in system above 300000 (DK 11.03.2008)
//	  sfactor = 1.;       // Workaround for very large systems (insertion breaks the EFD convergence)
  if( k >= 0 )
       pm.YF[k] = 0.;

  for(long int j=jStart; j<jEnd; j++ )
  {
     switch( pm.DCC[j] )
     {
       case DC_AQ_PROTON:
       case DC_AQ_ELECTRON:
       case DC_AQ_SPECIES:
       case DC_AQ_SURCOMP:
            if( k >= 0 || pm.Y[j] < pm.DFYaqM )
               pm.Y[j] =  pm.DFYaqM;
           break;
       case DC_AQ_SOLVCOM:
       case DC_AQ_SOLVENT:
            if( k >= 0 || pm.Y[j] < pm.DFYwM )
                pm.Y[j] =  pm.DFYwM;
            break;
       case DC_GAS_H2O:
       case DC_GAS_CO2:
       case DC_GAS_H2:
       case DC_GAS_N2:
       case DC_GAS_COMP:
       case DC_SOL_IDEAL:
case DC_SCM_SPECIES:
            if( k >= 0 || pm.Y[j] < pm.DFYidM )
                  pm.Y[j] = pm.DFYidM;
             break;
       case DC_SOL_MINOR: case DC_SOL_MINDEP:
            if( k >= 0 || pm.Y[j] < pm.DFYhM )
                   pm.Y[j] = pm.DFYhM;
             break;
       case DC_SOL_MAJOR: case DC_SOL_MAJDEP:
            if( k >= 0 || pm.Y[j] < pm.DFYrM )
                  pm.Y[j] =  pm.DFYrM;
             break;
       case DC_SCP_CONDEN:
             if( k >= 0 )
             {                // Added 05.11.2007 DK
                 pm.Y[j] =  pm.DFYsM;
                 break;
             }
             if( pm.Y[j] < pm.DFYcM )
                  pm.Y[j] =  pm.DFYcM;
              break;
                    // implementation for adsorption?
       default:
             if( k >= 0 || pm.Y[j] < pm.DFYaqM )
                   pm.Y[j] =  pm.DFYaqM;
             break;
     }
     if( k >=0 )
     pm.YF[k] += pm.Y[j];
   } // i
}

/// The effective budget: GEMS3K_FILLOUT_BUDGET if set (negative = unset), else the field. The
/// environment override is kept for a test case. Not cached, so it can be
/// changed within one process. Read by both the call site (which must snapshot pm.Y before
/// DC_RaiseZeroedOff()) and ApplyFilloutBudget(), so they agree.
double TMultiBase::FilloutBudgetValue() const
{
    const char* v = std::getenv( "GEMS3K_FILLOUT_BUDGET" );
    const double envF = ( v && *v ) ? atof( v ) : -1.;
    return ( envF >= 0. ) ? envF : base_param()->FilloutBudget;
}

/// pa_FilloutBudget: caps how much DC_RaiseZeroedOff()'s class constants may change the mass
/// balance. yLp is pm.Y as the simplex left it, before the raise.
void TMultiBase::ApplyFilloutBudget( const std::vector<double>& yLp )
{
    // GEMS3K_FILLOUT_BUDGET overrides the field (negative = unset, so 0 stays a usable value).
    const double f = FilloutBudgetValue();
    if( !( f > 0. ) || (long int)yLp.size() != (size_t)pm.L || !pm.A || !pm.B )
        return;
    const long int N = pm.N, L = pm.L;
    const long int Zlim = N - pm.E;          // ordinary ICs only, as MBR's own loops scan
    if( Zlim <= 0 )
        return;

    // All of the excess comes from the raise: the LP solution satisfies A n = b exactly
    // (except where the LP supplies none of an IC, when there is nothing to scale).
    std::vector<double> raised( (size_t)Zlim, 0. );
    for( long int j = 0; j < L; j++ )
    {
        const double add = pm.Y[j] - yLp[(size_t)j];
        if( add <= 0. )
            continue;
        for( long int i = 0; i < Zlim; i++ )
        {
            const double a = pm.A[ i + j*N ];
            if( a > 0. )
                raised[(size_t)i] += add * a;
        }
    }

    long int nScaled = 0;
    double worstS = 1.;
    for( long int j = 0; j < L; j++ )
    {
        const double add = pm.Y[j] - yLp[(size_t)j];
        if( add <= 0. )
            continue;
        double s = 1.;
        for( long int i = 0; i < Zlim; i++ )
        {
            const double a = pm.A[ i + j*N ];
            if( a <= 0. || !( pm.B[i] > 0. ) || raised[(size_t)i] <= 0. )
                continue;
            s = std::min( s, f * pm.B[i] / raised[(size_t)i] );
        }
        if( s < 1. )
        {
            pm.Y[j] = yLp[(size_t)j] + add * s;
            nScaled++;
            worstS = std::min( worstS, s );
        }
    }
    if( nScaled > 0 )
        native_trace_decide( "filloutbudget f=%.6e scaled=%ld of %ld worst_s=%.6e",
                             f, nScaled, (long)L, worstS );
}

/// Adjustment of primal approximation according to kinetic constraints
long int TMultiBase::MetastabilityLagrangeMultiplier()
{
    double E = base_param()->DKIN; //1E-8;  Default min value of Lagrange multiplier p
//    E = 1E-30;

    for(long int J=0;J<pm.L;J++)
    {
        if( pm.Y[J] < 0. )   // negative number of moles!
            return J;
        if( pm.Y[J] < min( pm.lowPosNum, pm.DcMinM ))
            continue;
// kg44 why use a switch? Much to complicated! Simply correct all the values that are to big or to small. 
// values that are in the intervall given by DLL and DUL need no change.	
        if(pm.Y[J]<pm.DLL[J])
	{
	  if ((pm.DUL[J] - pm.DLL[J])/2.0 > E) 
	    pm.Y[J]=pm.DLL[J]+E;
	  else 
	    pm.Y[J]=pm.DLL[J]+(pm.DUL[J]-pm.DLL[J])/2.0; // this seems to work better than setting it directly to constraints
	}
        if (pm.Y[J]>pm.DUL[J])
	{
	  if ((pm.DUL[J] - pm.DLL[J])/2.0 > E) 
	    pm.Y[J]=pm.DUL[J]-E;
	  else 
	    pm.Y[J]=pm.DLL[J]+(pm.DUL[J]-pm.DLL[J])/2.0; // this seems to work better than setting it directly to constraints
	}
	  
    }   // J
    return -1L;
}

/// Calculation of weight multipliers for DCs
// True if the pure solid at DC index jb has the same formula as a member of a present solid solution or melt:
// the two compete, so the trace-solid weight and stop test leave it alone.
static bool pure_solid_has_present_twin( const MULTI& pm, long int jb )
{
    for( long int k2 = 0, j2 = 0; k2 < pm.FIs; j2 += pm.L1[k2], k2++ )
    {
        if( pm.L1[k2] <= 1 || pm.PHC[k2] == PH_AQUEL || pm.PHC[k2] == PH_GASMIX || pm.PHC[k2] == PH_FLUID
            || !( pm.XF[k2] > pm.DSM ) ) continue;
        for( long int jj = j2; jj < j2 + pm.L1[k2]; jj++ )
        {
            bool same = true;
            for( long int i = 0; i < pm.N && same; i++ ) same = pm.A[i + jj*pm.N] == pm.A[i + jb*pm.N];
            if( same ) return true;
        }
    }
    return false;
}

void TMultiBase::WeightMultipliers( bool square )
{
  long int J;
  double  W1, W2;

  for( J=0; J<pm.L; J++)
  {
    switch( pm.RLC[J] )
    {
      case NO_LIM:
      case LOWER_LIM:
           W1=(pm.Y[J]-pm.DLL[J]);
           if( square )
           {
             if(fabs(W1) > 1.34e120)    //  1.34e154
             {
                 if(signbit(W1))
                      W1 = -1.34e120;
                 else
                     W1 = 1.34e120;
             }
             pm.W[J]= W1 * W1;
           }
           else
             pm.W[J] = max( W1, 0. );
           break;
      case UPPER_LIM:
           W1=(pm.DUL[J]-pm.Y[J]);
           if( square )
           {
               if(fabs(W1) > 1.34e120)
               {
                  if(signbit(W1))
                     W1 = -1.34e120;
                  else
                     W1 = 1.34e120;
               }
               pm.W[J]= W1 * W1;
           }
           else
             pm.W[J] = max( W1, 0.);
           break;
      case BOTH_LIM:
           W1=(pm.Y[J]-pm.DLL[J]);
           W2=(pm.DUL[J]-pm.Y[J]);
           if( square )
           {
              if(fabs(W1) > 1.34e120)
              {
                 if(signbit(W1))
                   W1 = -1.34e120;
                 else
                   W1 = 1.34e120;
               }
             W1 = W1*W1;
             if(fabs(W2) > 1.34e120)
             {
                if(signbit(W2))
                   W2 = -1.34e120;
                else
                   W2 = 1.34e120;
             }
             W2 = W2*W2;
           }
           pm.W[J]=( W1 < W2 ) ? W1 : W2 ;
           if( !square && pm.W[J] < 0. ) pm.W[J]=0.;
           break;
      default: // error
          setErrorMessage( 16, "E16IPM: IPM Main Descent:", "Error in codes of some DC metastability constraints" );
          Error( pm.errorCode, pm.errorBuf );
    }
  } // J
  // pa_IpmTraceSolidWeight: a present pure solid that still tends to grow is weighted as if it held at least this fraction
  // of the total amount, in the IPM step and in the stop test, so a trace amount does not stop it short of saturation.
  // Not for a pure solid with the same formula as a member of a present solid solution: the two compete.
  // Warm starts; a cold start only after its stop test found such a solid (pa_IpmTraceSolidStop): on its way it passes many.
  const double kTraceSolidW = base_param()->IpmTraceSolidWeight;
  if( !square && kTraceSolidW > 0. && ( pm.pNP != 0 || s_ipmTswLate ) && pm.MU && pm.L1 && pm.PHC )
  {
      double total = 0.;
      for( J = 0; J < pm.L; J++ ) if( pm.Y[J] > 0. ) total += pm.Y[J];
      const double w0 = kTraceSolidW * total;
      for( long int k = 0, jb = 0; k < pm.FI; jb += pm.L1[k], k++ )
      {
          const char ph = pm.PHC[k];
          if( pm.L1[k] != 1 || ph == PH_AQUEL || ph == PH_GASMIX || ph == PH_FLUID || ph == PH_PLASMA ) continue;
          if( !( pm.Y[jb] > pm.DcMinM ) || !( pm.W[jb] < w0 ) || pm.RLC[jb] == UPPER_LIM || !( pm.MU[jb] > 0. ) ) continue;
          // not for a pure solid with the same formula as a member of a present solid solution: the two compete
          if( !pure_solid_has_present_twin( pm, jb ) )
          {
              // never more than the room left below an upper limit: the solid cannot grow past it
              pm.W[jb] = pm.RLC[jb] == BOTH_LIM ? std::min( w0, std::max( pm.DUL[jb] - pm.Y[jb], 0. ) ) : w0;
              if( !( pm.W[jb] > 0. ) ) continue;
              if( s_ipmTraceSolidW++ == 0 )
              {
                  native_trace_decide( "tracesolidweight phase=%ld amount=%.3e weight=%.3e", k, pm.Y[jb], w0 );
                  ipm_logger->debug( "IPM solver: the trace solid {} still tends to grow; its weight is raised to {:g} mol",
                                     char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ), w0 );
              }
          }
      }
  }
}

#define  a(j,i) ((*(pm.A+(i)+(j)*Na)))

#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
// The following diagnostics (condition-number estimation, per-phase timing) add real overhead
// per linear solve, so they are compiled only with the CMake option
// ENABLE_BENCHMARK_DIAGNOSTICS. Other benchmark-only instrumentation should use the same macro.

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Cheap proxy for conditioning: ratio of largest to smallest |diagonal|
/// entry of the (symmetric) IPM matrix AA (N x N, column-major, AA[i+k*N]).
/// O(N), computed before any decomposition. Returns +inf if the smallest
/// diagonal magnitude is (numerically) zero.
static double DiagRatioConditionProxy( const double* AA, long int N )
{
    if( N <= 0 )
        return 0.;
    double diag_max = 0., diag_min = std::numeric_limits<double>::max();
    for( long int i = 0; i < N; i++ )
    {
        double d = fabs( AA[i + i*N] );
        if( d > diag_max )
            diag_max = d;
        if( d < diag_min )
            diag_min = d;
    }
    if( diag_min < 1e-300 )
        return std::numeric_limits<double>::infinity();
    return diag_max / diag_min;
}

/// A few steps of power iteration on the symmetric matrix AA (N x N,
/// column-major, AA[i+k*N]) to estimate its largest-magnitude eigenvalue.
/// Reuses no factorization (plain matrix-vector products) so it works
/// regardless of whether Cholesky or LU ends up solving the system.
static double PowerIterationMaxEig( const double* AA, long int N, int iters )
{
    if( N <= 0 )
        return 0.;
    std::vector<double> x(N), Ax(N);
    for( long int i = 0; i < N; i++ )
        x[i] = 1. + 0.001 * (double)(i % 7);

    double lambda_max = 0.;
    for( int it = 0; it < iters; it++ )
    {
        for( long int i = 0; i < N; i++ )
        {
            double s = 0.;
            for( long int j = 0; j < N; j++ )
                s += AA[i + j*N] * x[j];
            Ax[i] = s;
        }
        double norm = 0.;
        for( long int i = 0; i < N; i++ )
            norm += Ax[i]*Ax[i];
        norm = sqrt( norm );
        if( norm < 1e-300 )
            return 0.;
        for( long int i = 0; i < N; i++ )
            x[i] = Ax[i] / norm;
        lambda_max = norm;
    }
    return lambda_max;
}

/// A few steps of inverse iteration using an already-computed factorization
/// (JAMA::Cholesky or JAMA::LU, both expose Array1D<double> solve(const
/// Array1D<double>&)) to estimate the smallest-magnitude eigenvalue of the
/// factorized matrix. Cheap: each step is just a triangular solve reusing
/// the factors already paid for by the main solve() call.
template <class Decomp>
static double InverseIterationMinEig( Decomp& decomp, long int N, int iters )
{
    if( N <= 0 )
        return 0.;
    Array1D<double> x(N);
    for( long int i = 0; i < N; i++ )
        x[(int)i] = 1. + 0.001 * (double)(i % 7);

    double inv_norm = 0.;
    for( int it = 0; it < iters; it++ )
    {
        Array1D<double> y = decomp.solve( x );
        double norm = 0.;
        for( long int i = 0; i < N; i++ )
            norm += y[(int)i]*y[(int)i];
        norm = sqrt( norm );
        if( norm < 1e-300 )
            return std::numeric_limits<double>::infinity();
        for( long int i = 0; i < N; i++ )
            x[(int)i] = y[(int)i] / norm;
        inv_norm = norm;
    }
    if( inv_norm < 1e-300 )
        return std::numeric_limits<double>::infinity();
    return 1. / inv_norm;
}
#endif // GEMS3K_BENCHMARK_DIAGNOSTICS

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// pa_IpmAugmentedKKT = 1 or 2: the main-loop solve for pm.U that never forms A^T W A.
/// Both modes solve (A_act^T W A_act + D) u = A_act^T W F over the same species as the
/// normal-equations assembly below (Y > min(lowPosNum, DcMinM)), differing from it only by D
/// and rounding. pm.MU is not written here (DikinsCriterion() recomputes it from pm.U).
/// \return 0 solved, 2 singular - the caller then takes this step by the normal equations
///         (DECIDE ipmkkt-fallback). Never 1: the augmented solve must not fail where the
///         normal equations would have gone on.
long int TMultiBase::SolveIpmAugmented( long int N )
{
    g_solverWork.qr++;
    s_feasOk = false;
    const long int Na = pm.N;   // stride of the a(j,i) macro
    const long int mode = base_param()->IpmAugmentedKKT;
    const double kRescueRel = 1e-12;

    // Working arrays reused between calls (one set per thread); this runs on every IPM iteration.
    thread_local std::vector<long int> act;
    thread_local std::vector<double> dreg, Q, b, Rd, v;
    act.clear();
    for( long int jj = 0; jj < pm.L; jj++ )
        if( pm.Y[jj] > min( pm.lowPosNum, pm.DcMinM ) )
            act.push_back( jj );
    const long int La = (long int)act.size();

    // D is zero on every row some active species carries, and 1e-12 * max_i d_i on a row none
    // does (d_i = sum_j W_j a_ji^2, the normal matrix's own diagonal). A uniform D would move
    // the weak directions of u in this badly conditioned system.
    dreg.assign( (size_t)N, 0. );
    for( long int r = 0; r < La; r++ )
    {
        const long int j = act[(size_t)r];
        const double* Aj = pm.A + j*Na;
        for( long int i = 0; i < N; i++ )
        {   const double aji = Aj[i];
            dreg[(size_t)i] += pm.W[j] * aji * aji; }
    }
    double dmax = 0.;
    for( long int i = 0; i < N; i++ )
        dmax = std::max( dmax, dreg[(size_t)i] );
    if( !( dmax > 0. ) )
        return 2;                  // nothing active carries any IC: no scale to regularise with
    long int nZero = 0, iZero = -1;
    for( long int i = 0; i < N; i++ )
    {
        if( dreg[(size_t)i] > 0. )
            dreg[(size_t)i] = 0.;
        else
        {   // Zero-row rescue: u_i is undetermined; the floor sets it to 0 instead of failing.
            dreg[(size_t)i] = kRescueRel * dmax;
            if( iZero < 0 ) iZero = i;
            nZero++;
        }
    }
    if( nZero > 0 && ipmKktRescues++ == 0 )
        native_trace_decide( "ipmkkt-zerorow mode=%ld ics=%ld first=%s itg=%ld",
                             (long)mode, (long)nZero,
                             char_array_to_string( pm.SB[iZero], MAXICNAME ).c_str(), (long)pm.ITG );

    if( mode == 1 )
    {
        // Saddle-point form, dense LU with partial pivoting:
        //   [ I          -W A_act ] [ x ]   [ -W F ]
        //   [ -A_act^T   -D       ] [ u ] = [  0   ]
        const long int K = La + N;
        Array2D<double> KKT( K, K, 0.0 );
        Array1D<double> V( K, 0.0 );
        for( long int r = 0; r < La; r++ )
        {
            const long int j = act[(size_t)r];
            KKT[(int)r][(int)r] = 1.0;
            for( long int c = 0; c < N; c++ )
                KKT[(int)r][(int)(La + c)] = -pm.W[j] * a(j,c);
            V[(int)r] = -pm.W[j] * pm.F[j];
        }
        for( long int r = 0; r < N; r++ )
        {
            for( long int c = 0; c < La; c++ )
                KKT[(int)(La + r)][(int)c] = -a(act[(size_t)c], r);
            KKT[(int)(La + r)][(int)(La + r)] = -dreg[(size_t)r];
        }
        JAMA::LU<double> lu( KKT );
        if( !lu.isNonsingular() )
        {
            ipm_logger->warn("SolveIpmAugmented (pa_IpmAugmentedKKT=1): augmented matrix singular, "
                             "L_act={} N={}", La, N);
            return 2;
        }
        Array1D<double> S = lu.solve( V );
        for( long int i = 0; i < N; i++ )
            pm.U[i] = S[(int)(La + i)];
        return 0;
    }

    // mode 2: least squares  min |W^1/2 (A u - F)|^2 + u^T D u  by Householder QR of the
    // (La+N) x N stack [W^1/2 A_act ; D^1/2], right-hand side [W^1/2 F ; 0]. Column-major.
    const long int M = La + N;

    // pa_IpmQrSortPivot: on a large step, the same stack with its rows in decreasing order of size,
    // factorised with column pivoting. Rows of very different size (W_j follows the species amounts)
    // need both for the factorisation to be accurate on every row. Same rank test and fallback as below.
    if( base_param()->IpmQrSortPivot > 0 && La >= base_param()->IpmQrSortPivot )
    {
        thread_local Eigen::MatrixXd S;
        thread_local Eigen::VectorXd sb, su;
        thread_local std::vector<double> rsize, rscale;
        thread_local std::vector<long int> ord;
        thread_local Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr;
        rsize.resize( (size_t)M );
        rscale.resize( (size_t)La );
        for( long int r = 0; r < La; r++ )
        {
            const long int j = act[(size_t)r];
            const double* Aj = pm.A + j*Na;
            const double sw = sqrt( std::max( pm.W[j], 0. ) );
            double amax = 0.;
            for( long int c = 0; c < N; c++ )
                amax = std::max( amax, fabs( sw * Aj[c] ) );
            rscale[(size_t)r] = sw;
            rsize[(size_t)r] = amax;
        }
        for( long int i = 0; i < N; i++ )
            rsize[(size_t)(La + i)] = sqrt( dreg[(size_t)i] );
        // Rows of zero size (the regularisation rows of ICs that active species carry) do not change the
        // factorisation; they are left out.
        ord.clear();
        for( long int r = 0; r < M; r++ ) if( rsize[(size_t)r] > 0. ) ord.push_back( r );
        std::stable_sort( ord.begin(), ord.end(),
                          [&]( long int x, long int y ) { return rsize[(size_t)x] > rsize[(size_t)y]; } );
        const long int Ms = (long int)ord.size();
        if( Ms < N )
            return 2;
        // pa_IpmQrGivens: on a system with many elements, Givens rotations row by row; the pivoted QR below is the fallback.
        const bool useGivens = base_param()->IpmQrGivens > 0 && N >= base_param()->IpmQrGivens;
        if( useGivens )
        {
            // Rows are taken one at a time, largest first, and rotated into an upper triangular R.
            // Columns with few non-zero entries come first, so most rows start late and stay short.
            thread_local std::vector<long int> gperm, gcnt;
            thread_local std::vector<double> gRT, gw, gz;
            thread_local std::vector<char> gfill;
            gcnt.assign( (size_t)N, 0 );
            for( long int r = 0; r < La; r++ )
            {   const double* Aj = pm.A + act[(size_t)r]*Na;
                for( long int c = 0; c < N; c++ ) if( Aj[c] != 0. ) gcnt[(size_t)c]++; }
            gperm.resize( (size_t)N );
            for( long int c = 0; c < N; c++ ) gperm[(size_t)c] = c;
            std::stable_sort( gperm.begin(), gperm.end(),
                              [&]( long int x, long int y ) { return gcnt[(size_t)x] < gcnt[(size_t)y]; } );
            const long int W1 = N + 1;                      // R row c in gRT[c*W1 .. c*W1+N], column N = rhs
            gRT.assign( (size_t)(N*W1), 0. );
            gfill.assign( (size_t)N, 0 );
            gw.resize( (size_t)W1 );
            // Plain pointers: each access to a thread_local vector costs a lookup in the inner loop.
            double* const wv = gw.data();
            double* const RT = gRT.data();
            char* const fl = gfill.data();
            const long int* const pv = gperm.data();
            for( long int t = 0; t < Ms; t++ )
            {
                const long int r = ord[(size_t)t];
                long int c0 = N;
                if( r < La )
                {   const double* Aj = pm.A + act[(size_t)r]*Na;
                    const double sw = rscale[(size_t)r];
                    for( long int k = 0; k < N; k++ )
                    {   const double x = Aj[pv[k]];
                        wv[k] = sw * x;
                        if( x != 0. && c0 == N ) c0 = k; }
                    wv[N] = sw * pm.F[act[(size_t)r]]; }
                else
                {   const long int i = r - La;
                    for( long int k = 0; k < W1; k++ ) wv[k] = 0.;
                    for( long int k = 0; k < N; k++ ) if( pv[k] == i ) { wv[k] = rsize[(size_t)r]; c0 = k; } }
                for( long int c = c0; c < N; c++ )
                {
                    const double x = wv[c];
                    if( x == 0. ) continue;
                    double* Rc = RT + c*W1;
                    if( !fl[c] )
                    {   for( long int k = c; k < W1; k++ ) Rc[k] = wv[k];
                        fl[c] = 1;
                        break; }
                    const double a0 = Rc[c];
                    double hh = std::sqrt( a0 * a0 + x * x );          // std::hypot is several times slower
                    if( !( hh > 0. ) || !std::isfinite( hh ) ) hh = std::hypot( a0, x );   // squares out of range
                    const double cs = a0 / hh, sn = x / hh;
                    Rc[c] = hh;
                    for( long int k = c + 1; k < W1; k++ )
                    {   const double p = Rc[k], q = wv[k];
                        Rc[k] = cs * p + sn * q;
                        wv[k] = cs * q - sn * p; }
                }
            }
            double rmax = 0., rmin = HUGE_VAL;
            for( long int i = 0; i < N; i++ )
            {   const double d = fabs( gRT[(size_t)(i*W1 + i)] );
                rmax = std::max( rmax, d ); rmin = std::min( rmin, d ); }
            // A small diagonal entry without column pivoting is no safe rank verdict: such a step uses the pivoted QR below.
            if( rmax > 0. && rmin > 1e-12 * rmax )
            {
                gz.resize( (size_t)N );
                for( long int i = N - 1; i >= 0; i-- )
                {   double sacc = gRT[(size_t)(i*W1 + N)];
                    for( long int k = i + 1; k < N; k++ ) sacc -= gRT[(size_t)(i*W1 + k)] * gz[(size_t)k];
                    gz[(size_t)i] = sacc / gRT[(size_t)(i*W1 + i)]; }
                for( long int k = 0; k < N; k++ )
                    pm.U[gperm[(size_t)k]] = gz[(size_t)k];
                if( s_ipmQrGivens++ == 0 )
                {   native_trace_decide( "ipmqr-givens La=%ld N=%ld itg=%ld", (long)La, (long)N, (long)pm.ITG );
                    ipm_logger->debug( "IPM solver: steps solved by Givens rotations ({} species, {} elements)", La, N ); }
                if( s_feasKeep )
                {   s_feasR.assign( (size_t)(N*N), 0. ); s_feasPerm.resize( (size_t)N ); s_feasN = N;
                    for( long int i = 0; i < N; i++ ) for( long int c = i; c < N; c++ ) s_feasR[(size_t)(i*N + c)] = gRT[(size_t)(i*W1 + c)];
                    for( long int c = 0; c < N; c++ ) s_feasPerm[(size_t)c] = gperm[(size_t)c];
                    s_feasOk = true; }
                return 0;
            }
            if( s_ipmQrGivensFallback++ == 0 )
            {   native_trace_decide( "ipmqr-givens-fallback La=%ld N=%ld itg=%ld rmin/rmax=%.1e", (long)La, (long)N,
                                     (long)pm.ITG, rmax > 0. ? rmin / rmax : 0. );
                ipm_logger->debug( "IPM solver: Givens step too close to singular at iteration {}; pivoted QR used", pm.ITG ); }
        }
        S.resize( Ms, N );
        sb.resize( Ms );
        for( long int t = 0; t < Ms; t++ )
        {
            const long int r = ord[(size_t)t];
            if( r < La )
            {
                const long int j = act[(size_t)r];
                const double* Aj = pm.A + j*Na;
                const double sw = rscale[(size_t)r];
                for( long int c = 0; c < N; c++ )
                    S(t, c) = sw * Aj[c];
                sb[t] = sw * pm.F[j];
            }
            else
            {
                const long int i = r - La;
                S.row(t).setZero();
                S(t, i) = rsize[(size_t)r];
                sb[t] = 0.;
            }
        }
        qr.setThreshold( 1e-14 );
        qr.compute( S );
        if( s_ipmQrSortPivot++ == 0 )
            native_trace_decide( "ipmqr-sortpivot La=%ld N=%ld itg=%ld", (long)La, (long)N, (long)pm.ITG );
        if( qr.rank() < N )
        {
            ipm_logger->debug("SolveIpmAugmented (pa_IpmQrSortPivot): rank-deficient, rank {} of {}", (long)qr.rank(), N);
            return 2;
        }
        su = qr.solve( sb );
        for( long int i = 0; i < N; i++ )
            pm.U[i] = su[i];
        if( s_feasKeep )   // pa_IpmBalanceStep: keep R and the column permutation
        {
            const Eigen::MatrixXd Rm = qr.matrixR().topLeftCorner( N, N ).template triangularView<Eigen::Upper>();
            s_feasR.assign( (size_t)(N*N), 0. ); s_feasPerm.resize( (size_t)N ); s_feasN = N;
            for( long int i = 0; i < N; i++ ) for( long int c = i; c < N; c++ ) s_feasR[(size_t)(i*N + c)] = Rm( i, c );
            for( long int c = 0; c < N; c++ ) s_feasPerm[(size_t)c] = qr.colsPermutation().indices()[c];
            s_feasOk = true;
        }
        return 0;
    }
    // The top La rows of Q and b are overwritten in full below; only the bottom N rows need clearing.
    Q.resize( (size_t)M * (size_t)N );
    b.resize( (size_t)M );
    Rd.resize( (size_t)N );
    v.resize( (size_t)M );
    double* const Qd = Q.data();
    double* const bd = b.data();
    double* const vd = v.data();
    for( long int r = 0; r < La; r++ )
    {
        const long int j = act[(size_t)r];
        const double* Aj = pm.A + j*Na;
        const double sw = sqrt( std::max( pm.W[j], 0. ) );
        for( long int c = 0; c < N; c++ )
            Qd[(size_t)c * M + r] = sw * Aj[c];
        bd[r] = sw * pm.F[j];
    }
    for( long int i = 0; i < N; i++ )
    {
        double* qi = Qd + (size_t)i * M + La;
        std::fill( qi, qi + N, 0. );
        qi[i] = sqrt( dreg[(size_t)i] );
        bd[La + i] = 0.;
    }

    for( long int k = 0; k < N; k++ )
    {
        double* qk = Qd + (size_t)k * M;
        double nrm = 0.;
        for( long int r = k; r < M; r++ ) nrm += qk[r] * qk[r];
        nrm = sqrt( nrm );
        if( !( nrm > 0. ) )
        {
            ipm_logger->warn("SolveIpmAugmented (pa_IpmAugmentedKKT=2): zero column {} of {}", k, N);
            return 2;
        }
        const double alpha = ( qk[k] > 0. ) ? -nrm : nrm;
        double vn2 = 0.;
        for( long int r = k; r < M; r++ ) { vd[r] = qk[r]; }
        vd[k] -= alpha;
        for( long int r = k; r < M; r++ ) vn2 += vd[r] * vd[r];
        if( vn2 > 0. )
        {
            for( long int c = k; c < N; c++ )
            {
                double* qc = Qd + (size_t)c * M;
                double s = 0.;
                for( long int r = k; r < M; r++ ) s += vd[r] * qc[r];
                s *= 2. / vn2;
                for( long int r = k; r < M; r++ ) qc[r] -= s * vd[r];
            }
            double s = 0.;
            for( long int r = k; r < M; r++ ) s += vd[r] * bd[r];
            s *= 2. / vn2;
            for( long int r = k; r < M; r++ ) bd[r] -= s * vd[r];
        }
        Rd[(size_t)k] = qk[k];
    }
    double rmax = 0.;
    for( long int k = 0; k < N; k++ ) rmax = std::max( rmax, fabs( Rd[(size_t)k] ) );
    for( long int k = 0; k < N; k++ )
        if( !( fabs( Rd[(size_t)k] ) > 1e-14 * rmax ) )
        {
            ipm_logger->debug("SolveIpmAugmented (pa_IpmAugmentedKKT=2): rank-deficient R at {} of {}", k, N);
            return 2;
        }
    for( long int k = N - 1; k >= 0; k-- )
    {
        double s = b[(size_t)k];
        for( long int c = k + 1; c < N; c++ )
            s -= Qd[(size_t)c * M + k] * pm.U[c];
        pm.U[k] = s / Rd[(size_t)k];
    }
    if( s_feasKeep )   // pa_IpmBalanceStep: keep R (unpivoted)
    {
        s_feasR.assign( (size_t)(N*N), 0. ); s_feasPerm.resize( (size_t)N ); s_feasN = N;
        for( long int k = 0; k < N; k++ )
        {   s_feasR[(size_t)(k*N + k)] = Rd[(size_t)k];
            for( long int c = k + 1; c < N; c++ ) s_feasR[(size_t)(k*N + c)] = Qd[(size_t)c * M + k]; }
        for( long int c = 0; c < N; c++ ) s_feasPerm[(size_t)c] = c;
        s_feasOk = true;
    }
    return 0;
}

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Make and Solve a system of linear equations to find the dual vector
/// approximation using a method of Cholesky Decomposition. Good if a
/// square matrix R happens to be symmetric and positive defined.
/// If Cholesky Decomposition does not solve the problem, an attempt is done
/// to solve the SLE using method of LU Decomposition
/// (A = L*U , L is lower triangular ( has elements only on the diagonal and below )
///   U is is upper triangular ( has elements only on the diagonal and above))
/// \param
///    initAppr - Inital approximation point(true) or iteration of IPM (false)
///    N - dimension of the matrix R (number of equations)
/// \return 0  - solved OK;
///         1  - no solution, degenerated or inconsistent system
long int TMultiBase::MakeAndSolveSystemOfLinearEquations( long int N, bool initAppr )
{
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
    auto solve_t0 = std::chrono::steady_clock::now();
    double diag_ms = 0.;   // condition-number-diagnostics-only time, this call
    pm.SolveCallCount++;
#endif

    long int ii, i, jj, kk, k, Na = pm.N;


    // pa_IpmKktCond: a well-conditioned step is solved by the cheap normal equations below; the augmented solve
    // is used only when the condition estimate of the normal matrix is at or above pa_IpmKktCond.
    // pa_IpmBalanceStep = 1 needs the factor of the augmented solve.
    const bool tryNormal = !initAppr && base_param()->IpmAugmentedKKT > 0 && base_param()->IpmKktCond > 0.
                           && base_param()->IpmBalanceStep != 1;
    if( !initAppr && base_param()->IpmAugmentedKKT > 0 && !tryNormal )
    {
        const long int ret = SolveIpmAugmented( N );
        if( ret == 2 )
        {   // singular for the augmented solve: take this step by the normal equations below
            if( s_ipmKktFallbacks++ == 0 )
                native_trace_decide( "ipmkkt-fallback mode=%ld itg=%ld N=%ld",
                                     (long)base_param()->IpmAugmentedKKT, (long)pm.ITG, (long)N );
        }
        else
        {
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
            pm.SolveTimeMs += std::chrono::duration<double, std::milli>(
                                  std::chrono::steady_clock::now() - solve_t0 ).count();
            pm.CondNumTimeMs += diag_ms;
#endif
            return ret;
        }
    }

    Alloc_A_B( N );
    // Diagonal (Jacobi) preconditioning scale factors for the initAppr (MBR)
    // branch only - see the scaling block below the assembly for the rationale.
    // Left empty in the main-IPM (initAppr=false) branch, which is not
    // preconditioned.
    std::vector<double> Dscale;

    // Making the matrix of IPM linear equations
    for( kk = 0; kk < N; kk++)
        for( ii=0; ii < N; ii++ )
            (*(AA+(ii)+(kk)*N)) = 0.;

    {   // The matrix is symmetric: each pair is computed once and added to both entries.
        // a*b equals b*a exactly, so every entry gets the same sum as before.
        // The products a(j,i)*a(j,k) are kept between calls; (a*b)*w is the same sum as a*b*w.
        const NormalPairs& np = normal_pairs( pm, N, arrL, arrAN );
        for( jj=0; jj < pm.L; jj++ )
        {
            if( pm.Y[jj] > min( pm.lowPosNum, pm.DcMinM ) )
            {
                const double wj = pm.W[jj];
                for( long int e = np.start[(size_t)jj]; e < np.start[(size_t)jj+1]; e++ )
                {
                    const double v = np.prod[(size_t)e] * wj;
                    AA[np.at[(size_t)e]] += v;
                    if( np.mirror[(size_t)e] >= 0 )
                        AA[np.mirror[(size_t)e]] += v;
                }
            }
        }
    }

    if( initAppr )
        for( ii = 0; ii < N; ii++ )
            BB[ii] = pm.C[ii];
    else {
        for( ii = 0; ii < N; ii++ )
            BB[ii] = 0.;
        for( jj=0; jj < pm.L; jj++ )
            if( pm.Y[jj] > min( pm.lowPosNum, pm.DcMinM ) )
                for( i = arrL[jj]; i < arrL[jj+1]; i++ )
                {   ii = arrAN[i];
                    if( ii >= N )
                        continue;
                    BB[ii] += pm.F[jj] * a(jj,ii) * pm.W[jj];
                }
    }

    // Diagonal (Jacobi) preconditioning of the initAppr (MBR) Schur-complement matrix:
    // A' = D*A*D, B' = D*B with D = diag(1/sqrt(|A_ii|)), which keeps symmetry and positive
    // definiteness and normalises every nonzero diagonal entry to 1. The dual is unscaled
    // (U = D*U') at the unpack site below. A row with a structurally zero diagonal gets
    // Dscale = 1 (it is singular anyway and goes to the existing singular-matrix path).
    // Rescaling cannot repair a genuine near-singularity of A D^-1 A^T (e.g. the H and O rows
    // tied by water's fixed 2:1 stoichiometry).
    if( initAppr )
    {
        Dscale.assign( N, 1. );
        for( ii = 0; ii < N; ii++ )
        {
            double d = fabs( *(AA+(ii)+(ii)*N) );
            if( d > 1e-300 )
                Dscale[ii] = 1. / sqrt( d );
        }
        for( kk = 0; kk < N; kk++ )
            for( ii = 0; ii < N; ii++ )
                (*(AA+(ii)+(kk)*N)) *= Dscale[ii] * Dscale[kk];
        for( ii = 0; ii < N; ii++ )
            BB[ii] *= Dscale[ii];
    }
    lastSystemKind = initAppr ? 1 : 2;   // kept for the failure dump
    lastSystemIter = pm.ITG;

#ifndef PGf90
    Array2D<double> A( N, N, AA );
    Array1D<double> B( N, BB );
#else
    Array2D<double> A( N, N);
    Array1D<double> B( N );
    for( kk = 0; kk < N; kk++)
        for( ii = 0; ii < N; ii++ )
            A[kk][ii] = (*(AA+(ii)+(kk)*N));
    for( ii = 0; ii < N; ii++ )
        B[ii] = BB[ii];
#endif

#ifndef NDEBUG
        ipm_logger->debug("MakeAndSolveSystemOfLinearEquations\n {} \n {} \n",
                          A.to_string(), B.to_string());
#endif

#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
    // Condition-number diagnostics: cheap diagonal-ratio proxy (always available)
    // and a power-iteration estimate of the largest eigenvalue (reused below for
    // both the Cholesky and LU branches, whichever ends up solving the system).
    // Timed separately from the rest of the solve (diag_ms) so its cost can be
    // attributed per system instead of inferred from noisy whole-call timing.
    auto diag_t0 = std::chrono::steady_clock::now();
    pm.CondNumDiag = std::max( pm.CondNumDiag, DiagRatioConditionProxy( AA, N ) );
    double lambda_max = PowerIterationMaxEig( AA, N, 6 );
    diag_ms += std::chrono::duration<double, std::milli>(
                   std::chrono::steady_clock::now() - diag_t0 ).count();
#endif

    // From here on, the NIST TNT Jama/C++ linear algebra package is used
    //    (credit: http://math.nist.gov/tnt/download.html)
    // this routine constructs the Cholesky decomposition, A = L x LT .
    JAMA::Cholesky<double> chol(A);
    if( tryNormal )
    {   // (largest / smallest diagonal of the Cholesky factor) squared: a cheap estimate that can be lower than the
        // true condition number; pa_IpmKktCond is set by measurement with this estimate
        bool useNormal = false;
        if( chol.is_spd() )
        {   const Array2D<double> Lf = chol.getL();
            double lmax = 0., lmin = 1e300;
            for( long int q = 0; q < N; q++ )
            {   const double v = fabs( Lf[(int)q][(int)q] ); lmax = std::max( lmax, v ); lmin = std::min( lmin, v ); }
            useNormal = lmin > 0. && ( lmax / lmin ) * ( lmax / lmin ) < base_param()->IpmKktCond; }
        if( useNormal )
        {   g_solverWork.ne++;
            if( s_ipmKktNormal++ == 0 )
                native_trace_decide( "ipmkkt-normal cond<%.1e itg=%ld", base_param()->IpmKktCond, (long)pm.ITG ); }
        else
        {   const long int ret = SolveIpmAugmented( N );
            if( ret != 2 )
            {
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
                pm.SolveTimeMs += std::chrono::duration<double, std::milli>(
                                      std::chrono::steady_clock::now() - solve_t0 ).count();
                pm.CondNumTimeMs += diag_ms;
#endif
                return ret;
            }
            if( s_ipmKktFallbacks++ == 0 )
                native_trace_decide( "ipmkkt-fallback mode=%ld itg=%ld N=%ld",
                                     (long)base_param()->IpmAugmentedKKT, (long)pm.ITG, (long)N ); }
    }
 #ifndef NDEBUG
    ipm_logger->debug("Cholesky Decomposition\n{}", chol.to_string());
 #endif

    if( chol.is_spd() )
    {
        B = chol.solve( B );
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
        auto inv_t0 = std::chrono::steady_clock::now();
        double lambda_min = InverseIterationMinEig( chol, N, 6 );
        diag_ms += std::chrono::duration<double, std::milli>(
                       std::chrono::steady_clock::now() - inv_t0 ).count();
        double cond = ( lambda_min > 1e-300 ) ? lambda_max / lambda_min
                                               : std::numeric_limits<double>::infinity();
        pm.CondNum = std::max( pm.CondNum, cond );
#endif
    }
    else
    {
        // no solution by Cholesky decomposition; Trying the LU Decompositon
        // The LU decompostion with pivoting always exists, even if the matrix is
        // singular, so the constructor will never fail.
        JAMA::LU<double> lu(A);
                // The primary use of the LU decomposition is in the solution
        // of square systems of simultaneous linear equations.
        // This will fail if isNonsingular() returns false.
        if( !lu.isNonsingular() )
        {
            // Singular matrix — log diagnostics to identify the cause
            ipm_logger->debug("MakeAndSolveSystemOfLinearEquations FAILED:");
            ipm_logger->debug("LU Decomposition\n{}", lu.to_string());
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
            pm.CondNum = std::numeric_limits<double>::infinity();
#endif
            for( long int r=0; r<N; r++ )
            {
                double row_norm = 0.0;
                for( long int c=0; c<N; c++ )
                    row_norm += std::abs( *(AA+(r)+(c)*N) );
                if( row_norm < 1e-20 )
                    ipm_logger->trace("  IC[{}] B={:.3e} — zero row, "
                                      "no active species contribute to this IC",
                                      r, pm.B[r]);
            }
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
            pm.SolveTimeMs += std::chrono::duration<double, std::milli>(
                                  std::chrono::steady_clock::now() - solve_t0 ).count();
            pm.CondNumTimeMs += diag_ms;
#endif
            return 1; // Singular matrix - too bad! No solution ...
        }

        B = lu.solve( B );
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
        auto inv_t0 = std::chrono::steady_clock::now();
        double lambda_min = InverseIterationMinEig( lu, N, 6 );
        diag_ms += std::chrono::duration<double, std::milli>(
                       std::chrono::steady_clock::now() - inv_t0 ).count();
        double cond = ( lambda_min > 1e-300 ) ? lambda_max / lambda_min
                                               : std::numeric_limits<double>::infinity();
        pm.CondNum = std::max( pm.CondNum, cond );
#endif
    }

    if( initAppr )
    {
        // Unscale: the system just solved was A'U' = B' with A' = D*A*D (the
        // preconditioned matrix assembled above), so the true dual is U = D*U'.
        for( ii = 0; ii < N; ii++ )
            pm.Uefd[ii] = B[(int)ii] * Dscale[ii];
    }
    else {
        for( ii = 0; ii < N; ii++ )
            pm.U[ii] = B[(int)ii];
    }
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
    pm.SolveTimeMs += std::chrono::duration<double, std::milli>(
                          std::chrono::steady_clock::now() - solve_t0 ).count();
    pm.CondNumTimeMs += diag_ms;
#endif
    return 0;
}

#undef a

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of MU values (in the vector of direction of descent) and Dikin criterion
/// \param initAppr - use in MassBalanceRefinement() (true) or main iteration of IPM (false)
/// \param N - dimension of the matrix R (number of equations)
double TMultiBase::DikinsCriterion(  long int N, bool initAppr )
{
  long int  J;
  double Mu, PCI=0., qMu;

  for(J=0;J<pm.L;J++)
  {
    if( pm.Y[J] > min( pm.lowPosNum, pm.DcMinM ) )
    {
      if( initAppr )
      {
          Mu = DC_DualChemicalPotential( pm.Uefd, pm.A+J*pm.N, N, J );
          qMu = Mu*pm.W[J];
          if( fabs(qMu) > 1.34e120 )  // workaround of NAN in PCI += qMu*qMu
          {
            if(signbit(qMu))
              qMu = -1.34e120;
            else
              qMu = 1.34e120;
          }
          pm.MU[J] = qMu;
          PCI += qMu*qMu;
//          PCI += sqrt(fabs(qMu));  // Experimental - absolute differences?
      }
      else {
          Mu = DC_DualChemicalPotential( pm.U, pm.A+J*pm.N, N, J );
          Mu -= pm.F[J];
          qMu =  Mu*pm.W[J];
          pm.MU[J] = qMu;
          PCI += fabs(qMu);
//          PCI += qMu*qMu;    // sum of squares (see Chudnenko ea 2001 report)
//          PCI += fabs(qMu*Mu);   // As it was before 2009
      }
    }
    else
      pm.MU[J]=0.; // initializing dual potentials
  }
  if( initAppr )
  {
     if( PCI > pm.lowPosNum  )
     {
         PCI=1./sqrt(PCI);
//         PCI = 1./PCI;
//         PCI = 1./PCI/PCI;
     }
         else PCI=1.; // zero Psi value ?
  }
  else {  // if PCI += qMu * qMu
          ;
//      PCI = sqrt( PCI );
//      PCI *= PCI;
  }

  ipm_logger->trace("DikinsCriterion {}", PCI);
  return PCI;
}

/// pa_IpmBrineDryStart: a brine start (Pitzer, EUNIQUAC or ELVIS water) with almost no water gets its water
/// raised to the set fraction of the most water the bulk can form. The brine models fail when almost no water is left.
void TMultiBase::BrineDryStart( double frac )
{
    if( frac <= 0. || pm.LO < 0 || pm.FIs <= 0 || pm.PHC[0] != PH_AQUEL )
        return;
    const char m = pm.sMod[0][0];
    if( m != 'Z' && m != 'Q' && m != 'J' )
        return;
    double bH = 0., bO = 0.;
    for( long int i = 0; i < pm.N; i++ )
    {
        std::string ic = char_array_to_string( pm.SB[i], MAXICNAME );
        ic.erase( ic.find_last_not_of( " \t" ) + 1 );
        if( ic == "H" ) bH = pm.B[i];
        if( ic == "O" ) bO = pm.B[i];
    }
    double wNew = frac * std::min( 0.5 * bH, bO );
    if( pm.DUL && pm.DUL[pm.LO] < 1e6 ) wNew = std::min( wNew, pm.DUL[pm.LO] );   // never above the input limit on water
    if( pm.Y[pm.LO] < wNew && wNew > pm.XwMinM )
    {
        native_trace_decide( "ipmbrinestart water=%.3e raised=%.3e", pm.Y[pm.LO], wNew );
        ipm_logger->debug( "Brine start: water raised from {:.3e} to {:.3e} mol", pm.Y[pm.LO], wNew );
        pm.Y[pm.LO] = wNew;
    }
}

/// Estimation of the descent step length LM
/// \param initAppr - MBR() (true) or iteration of IPM (false)
double TMultiBase::StepSizeEstimate(  bool initAppr )
{
    long int J, Z = -1;
    double LM=1., LM1=1., Mu;

    for(J=0;J<pm.L;J++)
    {
        Mu = pm.MU[J];
        if( pm.RLC[J]==NO_LIM || pm.RLC[J]==LOWER_LIM || pm.RLC[J]==BOTH_LIM )
        {
            if( Mu < 0 && fabs(Mu) > pm.lowPosNum )
            {
                if( Z == -1 )
                {
                    Z = J;
                    LM = (-1)*(pm.Y[Z]-pm.DLL[Z])/Mu;
                }
                else
                {
                    LM1 = (-1)*(pm.Y[J]-pm.DLL[J])/Mu;
                    if( LM > LM1)
                        LM = LM1;
                }
            }
        }
        if( pm.RLC[J]==UPPER_LIM || pm.RLC[J]==BOTH_LIM )
        {
            if( Mu > pm.lowPosNum ) // *100.)
            {
                if( Z == -1 )
                {
                    Z = J;
                    LM = (pm.DUL[Z]-pm.Y[Z])/Mu;
                }
                else
                {
                    LM1=(pm.DUL[J]-pm.Y[J])/Mu;
                    if( LM>LM1)
                        LM=LM1;
                }
            }
        }
    }

    if( initAppr )
    {
        if( Z == -1 )
            LM = pm.PCI;
        else
            LM *= .95;     // Smoothing of final lambda value
    }
    else
    {
        if( Z == -1 ) {
            LM = 1./sqrt(pm.PCI);  // Might cause infinite loop in OptimizeStepSize() if PCI is too low?
        }
        //     LM = min( LM, 10./pm.DX );
        LM = min( LM, 1.0e10 );  // Set an empirical upper limit for LM to prevent freezing
    }
    return LM;
}

/// Restoring primal vectors Y and YF
void TMultiBase::Restore_Y_YF_Vectors()
{
    long int Z, I, JJ = 0;

    for( Z=0; Z<pm.FI ; Z++ )
    {
        if( pm.XF[Z] <= pm.DSM ||
                ( pm.PHC[Z] == PH_SORPTION &&
                  ( pm.XFA[Z] < base_param()->ScMin) ) )
        {
            pm.YF[Z]= 0.;
            if( pm.FIs && Z<pm.FIs )
                pm.YFA[Z] = 0.;
            for(I=JJ; I<JJ+pm.L1[Z]; I++)
            {
                pm.Y[I]=0.;
                pm.lnGam[I] = 0.;
            }
        }
        else
        {
            pm.YF[Z] = pm.XF[Z];
            if( pm.FIs && Z < pm.FIs )
                pm.YFA[Z] = pm.XFA[Z];
            for(I = JJ; I < JJ+pm.L1[Z]; I++)
                pm.Y[I]=pm.X[I];
        }
        JJ += pm.L1[Z];
    } // Z

}

/// Calculation of the system size scaling factor and modified thresholds/cutoffs/insertion values
/// Replaces calcSfactor()
double TMultiBase::RescaleToSize( bool /*standard_size*/ )
{
    double SizeFactor=1.;
    const BASE_PARAM *pa_p = base_param();

    pm.SizeFactor = 1.;
//  re-scaling numeric settings
    pm.DHBM = SizeFactor * pa_p->DHB; // Mass balance accuracy threshold
    pm.DXM =  SizeFactor * pa_p->DK;   // Dikin' convergence threshold
//    pm.DX = pa_p->DK;
    pm.DSM =  SizeFactor * pa_p->DS;   // Cutoff for solution phase amount
// Cutoff amounts for DCs
    pm.XwMinM = SizeFactor * pa_p->XwMin;  // cutoff for the amount of water-solvent
    pm.ScMinM = SizeFactor * pa_p->ScMin;  // cutoff for amount of the sorbent
    pm.DcMinM = SizeFactor * pa_p->DcMin;  // cutoff for Ls set (amount of solution phase component)
    // pa_DcMinMolecule: on a cold call the cutoff is one molecule in real moles, in internal units.
    if( pa_p->DcMinMolecule > 0 && !pm.pNP )
    {   pm.DcMinM = 1.66e-24 * ( ( pa_p->DG > 1e-5 && pm.TMols > 0. ) ? pm.SMols / pm.TMols : 1. );
        native_trace_decide( "dcminmolecule DcMinM=%.4e", pm.DcMinM ); }
    pm.PhMinM = SizeFactor * pa_p->PhMin;  // cutoff for single-comp.phase amount and its DC
  // insertion values before SolveSimplex() (re-scaled to system size)
    pm.DFYwM = SizeFactor * pa_p->DFYw;
    pm.DFYaqM = SizeFactor * pa_p->DFYaq;
    pm.DFYidM = SizeFactor * pa_p->DFYid;
    pm.DFYrM = SizeFactor * pa_p->DFYr;
    pm.DFYhM = SizeFactor * pa_p->DFYh;
    pm.DFYcM = SizeFactor * pa_p->DFYc;
    // Insertion value for PhaseSelection()
    pm.DFYsM = SizeFactor * pa_p->DFYs; // pure condenced phase and its DC

    return SizeFactor;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Internal memory allocation for IPM performance optimization
/// (since version 2.2.0)
//
void TMultiBase::Alloc_A_B( long int newN )
{
  if( AA && BB && (newN == sizeN) )
    return;
  Free_A_B();
  AA = new  double[newN*newN];
  BB = new  double[newN];
  sizeN = newN;
}

std::string TMultiBase::LastLinearSystemText() const
{
    if( lastSystemKind == 0 || !AA || !BB || sizeN <= 0 )
        return "";
    const long int N = sizeN;
    std::string s;
    s += fmt::format( "Last linear system of the GEMS3K IPM solver: {} of the element balances ({} step, IPM iteration {})\n",
                      lastSystemKind == 1 ? "scaled Jacobian" : "Jacobian", lastSystemKind == 1 ? "mass balance refinement" : "main descent", lastSystemIter );
    s += "Key: each row and each column is one element, in the order of the list below.\n"
         "  M[i][k] = sum over present species j of a(j,i) * a(j,k) * W(j)\n"
         "  a(j,i) = number of atoms of element i in species j (the formula matrix)\n"
         "  W(j)   = weight of species j in this step (its distance to its nearest limit, mostly its amount)\n";
    if( base_param()->IpmAugmentedKKT > 0 )
        s += "Note: pa_IpmAugmentedKKT is on, so steps of the main descent may solve another form of the system,\n"
             "      which is not kept. This is the last system in the form below.\n";
    if( lastSystemKind == 1 )
        s += "  In this step rows and columns are scaled so that each nonzero diagonal entry is 1.\n"
             "  b[i]   = mass balance residual of element i (bulk amount minus the amount in the species), scaled\n"
             "           in the same way. A large b[i], of either sign, means that the species amounts are far from\n"
             "           the bulk amount, for example because of the limits set for some species.\n";
    else
        s += "  b[i]   = sum over present species j of a(j,i) * F(j) * W(j), F(j) = reduced chemical potential\n";
    s += "  The solution gives the chemical potential of each element.\n"
         "  A row of zeros: no present species holds that element.\n";
    // M is a Gram matrix: two rows are proportional if M[i][k]^2 = M[i][i] * M[k][k]. The test has a tolerance.
    for( long int i = 0; i < N; i++ )
        for( long int k = i + 1; k < N; k++ )
        {
            const double d = sqrt( fabs( AA[i + i*N] ) ) * sqrt( fabs( AA[k + k*N] ) );
            if( d > 0. && fabs( AA[i + k*N] ) >= ( 1. - 1e-10 ) * d )
                s += fmt::format( "  The rows of {} and {} are proportional or almost proportional: the solution can be inaccurate or not unique.\n",
                                  name_for_message( pm.SB[i], MAXICNAME ), name_for_message( pm.SB[k], MAXICNAME ) );
        }
    s += "Elements:";
    for( long int i = 0; i < N; i++ )
        s += fmt::format( " {}={}", i, name_for_message( pm.SB[i], MAXICNAME ) );
    s += "\n" + fmt::format( "{:>8}", "" );
    for( long int k = 0; k < N; k++ )
        s += fmt::format( " {:>12}", name_for_message( pm.SB[k], MAXICNAME ) );
    s += fmt::format( " | {:>12}\n", "b" );
    for( long int i = 0; i < N; i++ )
    {
        s += fmt::format( "{:>8}", name_for_message( pm.SB[i], MAXICNAME ) );
        for( long int k = 0; k < N; k++ )
            s += fmt::format( " {:>12.5e}", AA[i + k*N] );
        s += fmt::format( " | {:>12.5e}\n", BB[i] );
    }
    return s;
}

std::string TMultiBase::LastLinearSystemCsv() const
{
    if( lastSystemKind == 0 || !AA || !BB || sizeN <= 0 )
        return "";
    const long int N = sizeN;
    std::string s = "element";
    for( long int k = 0; k < N; k++ )
        s += "," + name_for_message( pm.SB[k], MAXICNAME );
    s += ",b\n";
    for( long int i = 0; i < N; i++ )
    {
        s += name_for_message( pm.SB[i], MAXICNAME );
        for( long int k = 0; k < N; k++ )
            s += fmt::format( ",{:.17g}", AA[i + k*N] );
        s += fmt::format( ",{:.17g}\n", BB[i] );
    }
    return s;
}

void TMultiBase::Free_A_B()
{
  if(AA)
    { delete[] AA; AA = 0; }
  if(BB)
    { delete[] BB; BB = 0; }
  sizeN = 0;
}

#define  a(j,i) ((*(pm.A+(i)+(j)*pm.N)))
/// Building an index list of non-zero elements of the matrix pm.A
void TMultiBase::Build_compressed_xAN()
{
 long int ii, jj, k;

 // Calculate number of non-zero elements in A matrix
 k = 0;
 for( jj=0; jj<pm.L; jj++ )
   for( ii=0; ii<pm.N; ii++ )
     if( fabs( a(jj,ii) ) > 1e-12 )
       k++;

   // Free old memory allocation
    Free_compressed_xAN();

   // Allocate memory
   arrL = new long int[pm.L+1];
   arrAN = new long int[k];

   // Set indexes in the index arrays
   k = 0;
   for( jj=0; jj<pm.L; jj++ )
   { arrL[jj] = k;
     for( ii=0; ii<pm.N; ii++ )
       if( fabs( a(jj,ii) ) > 1e-12 )
       {
        arrAN[k] = ii;
        k++;
       }
   }
   arrL[jj] = k;
}
#undef a

void TMultiBase::Free_compressed_xAN()
{
  if( arrL  )
    { delete[] arrL; arrL = 0;  }
  if( arrAN )
    { delete[] arrAN; arrAN = 0;  }
}

void TMultiBase::Free_internal()
{
  Free_compressed_xAN();
  Free_A_B();
 }

/// Internal memory allocation for IPM performance optimization
void TMultiBase::Alloc_internal()
{
// optimization 08/02/2007
 Alloc_A_B( pm.N );
 Build_compressed_xAN();
}

// add09
void TMultiBase::setErrorMessage( long int num, const char *code, const char * msg)
{
  size_t len_code, len_msg;
  pm.Ec  = num;
  len_code = strlen(code);
  if(len_code > 99)
      len_code = 99;
  memcpy( pm.errorCode, code, len_code );
  pm.errorCode[len_code] ='\0';
  len_msg = strlen(msg);
  if(len_msg > 1023)
      len_msg = 1023;
  memcpy( pm.errorBuf,  msg,  len_msg );
  pm.errorBuf[len_msg] ='\0';
}

void TMultiBase::addErrorMessage( const char * msg)
{
  auto len = strlen(pm.errorBuf);
  auto lenm = strlen( msg );
  if( len + lenm < 1023 )
  {
    memcpy(pm.errorBuf+len, msg, lenm);
    pm.errorBuf[len+lenm] ='\0';
  }
}

/// Added for implementation of divergence detection in dual solution 06.05.2011 DK
void TMultiBase::Alloc_uDD( long int newN )
{
    if( U_mean && U_M2 && U_CVo && U_CV && ICNud && (newN == nNu) )
      return;
    Free_uDD();
    U_mean = new  double[newN]; // w3 u mean values for r
    U_M2 = new  double[newN];   // w3 u mean values for r-1
    U_CVo = new  double[newN];  // w3 u mean difference for r-1
    U_CV = new  double[newN];   // w3 u mean difference for r
    ICNud = new long int[newN];
    nNu = newN;
}

void TMultiBase::Free_uDD()
{
    if( U_mean  )
      { delete[] U_mean; U_mean = 0; }
    if( U_M2  )
      { delete[] U_M2; U_M2 = 0; }
    if( U_CVo  )
      { delete[] U_CVo; U_CVo = 0; }
    if( U_CV  )
      { delete[] U_CV; U_CV = 0; }
    if( ICNud )
      { delete[] ICNud; ICNud = 0; }
    nNu = 0;
}

// The element potentials are compared from step to step. If an element balance follows from the others, one combination of
// the potentials has no effect on any species and can take any value; the check must not see it.
void TMultiBase::FindFreePotentials()
{
    uFree_.clear();
    const long int N = pm.N, L = pm.L;
    if( N < 2 || L < 1 || !pm.A || !pm.DUL )
        return;
    struct Known { std::vector<double> A; std::vector<char> on; std::vector<double> free; };
    static thread_local Known known;   // the formulas change only with another system
    std::vector<char> on( (size_t)L );
    for( long int j = 0; j < L; j++ ) on[(size_t)j] = pm.DUL[j] > 0.;
    if( known.on == on && known.A.size() == (size_t)( N*L )
        && std::memcmp( known.A.data(), pm.A, sizeof(double) * (size_t)( N*L ) ) == 0 )
    {
        uFree_ = known.free;
        return;
    }
    Eigen::MatrixXd M = Eigen::MatrixXd::Zero( N, N );
    std::vector<long int> used;
    for( long int j = 0; j < L; j++ )
        if( on[(size_t)j] )
        {
            const double* a = pm.A + j*N;
            used.clear();
            for( long int i = 0; i < N; i++ ) if( a[i] != 0. ) used.push_back( i );
            for( long int i : used )   // a species has only a few elements
                for( long int k : used ) M( i, k ) += a[i] * a[k];
        }
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es( M );
    if( es.info() == Eigen::Success )
        for( long int m = 0; m < N && es.eigenvalues()[m] < 1e-12 * es.eigenvalues()[N-1]; m++ )
            for( long int i = 0; i < N; i++ ) uFree_.push_back( es.eigenvectors()( i, m ) );
    known.A.assign( pm.A, pm.A + N*L ); known.on = on; known.free = uFree_;
    if( !uFree_.empty() )
    {
        native_trace_decide( "freepotentials n=%ld", (long)( uFree_.size() / (size_t)N ) );
        ipm_logger->debug( "IPM solver: {} element balance(s) follow from the others; the divergence check leaves out their free potentials",
                           uFree_.size() / (size_t)N );
    }
}

/// initializing data for u divergence detection
void TMultiBase::Reset_uDD( long int nr, bool trace )
{
    long int i;
    cnr = nr;
    for( i=0; i<nNu; i++)
    {
      U_mean[i] = 0.; U_M2[i] = 0.;
      U_CVo[i] = 0.; U_CV[i] = 0;
      ICNud[i] = -1L;
    }
    nCNud = 0;
    if ( trace )
    {
        ipm_logger->debug("UD3 trace: {}  SIA={}  Itr   C_D:  {}",
                          char_array_to_string(pm.stkey, EQ_RKLEN), pm.pNP, char_array_to_string(pm.SB1[0],MAXICNAME));
    }
    if( base_param()->PSM >= 3 )
    {
      TNode::ipmlog_file->debug(" UD3 trace: {}  SIA= {} Itr   C_D: {}",
                           char_array_to_string(pm.stkey, EQ_RKLEN), pm.pNP, char_array_to_string(pm.SB1[0],MAXICNAME));
    }
}

/// Incrementing mean u values for r-th (current) IPM iteration
void TMultiBase::Increment_uDD( long int r, bool trace )
{
    long int i;
    //double delta;
    cnr = r; // r+1;
    if( cnr == 0 )
        return;
    if( base_param()->PSM >= 3 )
    {
       TNode::ipmlog_file->debug("ncrement_uDD {}  {}", r, pm.PCI);
    }
    if( trace )
    {
        ipm_logger->debug("ncrement_uDD {}  {}", r, pm.PCI);
    }

    // the potentials without their free part
    std::vector<double>& u = uDetermined_;
    u.assign( pm.U, pm.U + nNu );
    for( size_t m = 0; m + (size_t)nNu <= uFree_.size(); m += (size_t)nNu )
    {
        double s = 0.;
        for( i=0; i<nNu; i++) s += uFree_[m+(size_t)i] * u[(size_t)i];
        for( i=0; i<nNu; i++) u[(size_t)i] -= s * uFree_[m+(size_t)i];
    }
    for( i=0; i<nNu; i++)
    {
// Calculating moving average of three u_i values
      switch( cnr )
      {
          case 1: U_mean[i] = u[(size_t)i];
                  U_M2[i] = U_mean[i];
                  U_CV[i] = 0.;
                  pm.Uc[i][0] = u[(size_t)i];
                  pm.Uc[i][1] = u[(size_t)i];
                  break;
          case 2: U_M2[i] = U_mean[i];
                  U_mean[i] = (u[(size_t)i] + pm.Uc[i][0] + pm.Uc[i][0] )/3.;
                  pm.Uc[i][1] = pm.Uc[i][0];
                  pm.Uc[i][0] = u[(size_t)i];
                  break;
          default:U_M2[i] = U_mean[i];
                  U_mean[i] = (u[(size_t)i] + pm.Uc[i][0] + pm.Uc[i][1])/3.;
                  pm.Uc[i][1] = pm.Uc[i][0];
                  pm.Uc[i][0] = u[(size_t)i];
                  break;
      }
      U_CVo[i] = U_CV[i];
      U_CV[i] = U_mean[i] - U_M2[i];
      //delta = fabs(U_CV[i] - U_CVo[i]);
      if( trace )
      {
        ipm_logger->debug("U={}  U_mean={} U_CV={}", pm.U[i],  U_mean[i], U_CV[i]);
      }
      if( base_param()->PSM >= 3 )
      {
         TNode::ipmlog_file->debug("U={}  U_mean={} U_CV={}", pm.U[i],  U_mean[i], U_CV[i]);

      }
//      delta = pm.U[i] - U_mean[i];
//      U_mean[i] += delta / cnr;
//      U_M2[i] += delta * ( pm.U[i] - U_mean[i] );
//      if( cnr > 2 )
//          U_CVo[i] = U_CV[i];
//      U_CV[i] = sqrt( U_M2[i]/cnr ) / fabs( U_mean[i] );
//      if( cnr < 2 )
//          U_CVo[i] = U_mean[i];
      // Copy of dual solution approximation
//      if( cnr < 2 )
//          pm.Uc[i][0] = pm.U[i];
//
    } // end for i
}

/// Checking for divergence in coef.variation of dual solution approximation.
/// Compares with CV value tolerance (mode = 0) or with CV increase
///          tolerance (mode = 1)
/// \return  0 if no divergence has been detected
///          >0 - number of diverging dual chemical potentials
///            (their IC names are collected in the ICNud list)
///
long int TMultiBase::Check_uDD( long int mode, double DivTol,  bool trace )
{
    long int i;
    double delta = 0., tol_gen=1., tolerance=1., log_bi=0.;
    bool FirstTime = true;

    tol_gen = DivTol;
    if( pm.PCI < 1 )
        tol_gen *= pm.PCI;
    if( cnr <= 1 || uDetermined_.size() != (size_t)nNu )
        return 0;
    const std::vector<double>& u = uDetermined_;   // as in Increment_uDD()

    //  Check here that pm.PCI is reasonable (i.e. C_D < 1)?
    //
    for( i=0; i<nNu; i++)
    {
        if( DivTol >= 1e6 )
            continue;     // Disabling divergence checks for complete tracing
        // Checking absolute ranges of u[i] - to be checked for 'exotic' systems!
        if( i == nNu-1 && pm.E && u[(size_t)i] >= -50. && u[(size_t)i] <= 100.) // charge
            continue;
        else if( u[(size_t)i] >= -600. && u[(size_t)i] <= 400. ) // range for other ICs
        {
            tolerance = tol_gen;
            log_bi = log( pm.B[i] );  // Fixed 11.07.2011 DK
            if( log_bi > 0. )
                tolerance = tol_gen / log_bi;
            if( log_bi < 0. )
                tolerance = tol_gen * -log_bi;
            if( tolerance < 1. )
                tolerance = 1.;     // To prevent dangerous low tolerances
            if( tolerance > DivTol)
                tolerance = DivTol; // To prevent useless high tolerances

            if( !mode ) // Monitor difference between new and old mean3 u_i
            {
                // Calculation of abs.difference of moving averages at r and r-1
                delta = fabs(U_mean[i] - U_M2[i]);
                if( delta <= tolerance || cnr <= 2 )
                    continue;
            }
            if( mode ) // Monitor the difference between differences between new and old mean3 u_i
            {
                // Calculation of abs.difference of moving average differences at r and r-1
                delta = fabs(U_CV[i] - U_CVo[i]);
                if( delta <= tolerance || cnr <= 2 )
                    continue;
            }
        }
        // Divergence detected
        ICNud[nCNud++] = i;
        if( FirstTime )
        {
            if( trace )
            {
                ipm_logger->debug(" Tol = {} | uDD ITG = {}", tol_gen, pm.ITG);
            }
            if( base_param()->PSM >= 3 )
            {
                TNode::ipmlog_file->debug(" Tol = {} | uDD ITG = {}", tol_gen, pm.ITG);
            }
            FirstTime = false;
        }
        if( trace )
        {
            ipm_logger->debug("Divergent ICs: {} | ln_bi= {} | Tol= {} |",
                              char_array_to_string(pm.SB[i], MAXICNAME), log_bi, tolerance);
        }
        if( base_param()->PSM >= 3 )
        {
            TNode::ipmlog_file->debug("Divergent ICs: {} | ln_bi= {} | Tol= {} |",
                                    char_array_to_string(pm.SB[i], MAXICNAME), log_bi, tolerance);
        }
    } // for i
    return nCNud;
}

//--------------------- End of ipm_main.cpp ---------------------------
