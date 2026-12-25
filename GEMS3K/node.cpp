//-------------------------------------------------------------------
// $Id$
//
/// \file node.cpp
/// Implementation of TNode class functionality including initialization
/// and execution of the GEM IPM 3 kernel
/// Works with DATACH and DATABR structures
//
// Copyright (c) 2005-2012 S.Dmytriyeva, D.Kulik, G.Kosakowski, F.Hingerl
// <GEMS Development Team, mailto:gems2.support@psi.ch>
//
// This file is part of the GEMS3K code for thermodynamic modelling
// by Gibbs energy minimization <http://gems.web.psi.ch/GEMS3K/>
//
// GEMS3K is free software: you can redistribute it and/or modify
// it under the terms of the GNU Lesser General Public License as
// published by the Free Software Foundation, either version 3 of
// the License, or (at your option) any later version.
//
// GEMS3K is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU Lesser General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with GEMS3K code. If not, see <http://www.gnu.org/licenses/>.
//-------------------------------------------------------------------

#include <new>
#include <atomic>
#include <chrono>
#include <ctime>
#include <fstream>
#include <algorithm>
#include <cmath>
#include "gems3k_timing.h"
#include "node.h"
#include "datach_api.h"
#include "num_methods.h"
#include "kinetics.h"
#include "v_service.h"
#include "jsonconfig.h"
#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/sinks/rotating_file_sink.h>
#include "lazy_file_sink.h"
#ifdef USE_OPTIMA_SOLVER
#include <Optima/Exception.hpp>
#endif


// Thread-safe logger to stdout with colors
std::shared_ptr<spdlog::logger> TNode::node_logger = gems3k_logger("tnode");
// Thread-safe logger to file !!!!  to do change
std::shared_ptr<spdlog::logger> TNode::ipmlog_file;// = spdlog::stdout_color_mt("ipmlog");

// Conversion factors
const double bar_to_Pa = 1e5,
m3_to_cm3 = 1e6,
kg_to_g = 1e3;

void TNode::write_ThermoFun_format_stream(std::iostream &stream, bool compact) {
    stream << thermo_json_string;
}

std::once_flag once_flag;

// Constructor of the class instance in memory for standalone GEMS3K or coupled program
TNode::TNode()
{
    std::call_once(once_flag, [](){
        // Thread-safe one-time operation
    if(!ipmlog_file) {
        // Another copy of GEMS3K in this process may have registered it already (see gems3k_logger)
        ipmlog_file = spdlog::get("ipmlog");
    }
    if(!ipmlog_file) {
        // ipmlog.txt is created when the first message is written, not here
        ipmlog_file = std::make_shared<spdlog::logger>("ipmlog",
                          gems3k_detail::make_lazy_file_sink(GemsSettings::with_directory("ipmlog.txt"),
                                                             GemsSettings::log_file_size,
                                                             GemsSettings::log_file_count));
        spdlog::register_logger(ipmlog_file);
    }
#ifdef USE_OPTIMA_SOLVER
    // Optima prints its warnings to std::cout unless told otherwise: send them to the "tnode" logger (debug level), so that
    // update_loggers(use_stdout, logfile, level) decides whether they reach the console, the log file, or nowhere
    Optima::setWarningHandler([](const std::string& message) {
        // The solver goes on after each of these notes; a failed solve reports its own error
        if(node_logger) node_logger->debug("Optima: {}", message);
    });
#endif
    });
    CSD = NULL;
    CNode = NULL;
    allocMemory();
    dbr_file_name = "dbr_file_name";
    load_thermodynamic_data = false;
}

TNode::TNode( const TNode& otherNode )
{
    CSD = 0;
    CNode = 0;

    allocMemory();
    dbr_file_name = otherNode.dbr_file_name;
    // the copy reads the DBR files and strings of the same input set
    current_input_set_name = otherNode.current_input_set_name;
    current_output_set_name = otherNode.current_output_set_name;
    // copy data from otherNode
    datach_copy( otherNode.CSD );
    databr_copy( otherNode.CNode );
    floorParkedAmount = otherNode.floorParkedAmount;   // the copy reports the same phases

    multi_ptr()->copyMULTI( *otherNode.multi_base );
    multi_ptr()->copyCallHistory( *otherNode.multi_base );
    // the copy computes the standard properties from the same ThermoFun data, not from the DATACH grid
    thermo_json_string = otherNode.thermo_json_string;
#ifndef NO_THERMOFUN
    if( otherNode.thermo_engine )
        load_ThermoEngine( thermo_json_string );
#endif
    // the targets go with the copy: the registered conditions and which of them came from the DBR
#ifdef USE_OPTIMA_SOLVER
    // a pH, Eh or logO2 condition reads the state of its own node, so it is made again for the copy;
    // this holds for the active conditions and for the program-set ones a DBR target has put aside
    auto rebind = [this]( std::vector<EqControlCondition> conds ) {
        std::vector<EqControlCondition> kept;
        for( auto& c : conds )
        {
            if( c.name != "pH" && c.name != "Eh" && c.name != "logO2" )
            {
                kept.push_back( c );
                continue;
            }
            multi_ptr()->ClearControlConditions();
            if( c.name == "pH" ) multi_ptr()->SetControlCondition_pH( c.target, c.tolerance );
            else if( c.name == "Eh" ) multi_ptr()->SetControlCondition_Eh( c.target, c.tolerance );
            else if( !multi_ptr()->SetControlCondition_logO2( c.target, c.tolerance ) )
            {
                // no usable O2 species in the copy: the condition is not carried over, and the caller is told
                node_logger->warn( "Node copy: the logO2 target ({}) is not carried over, because the copy has no usable O2 gas species",
                                   c.target );
                continue;
            }
            const EqControlCondition& fresh = multi_ptr()->GetControlConditions().front();
            c.defaultToleranceFn = fresh.defaultToleranceFn;
            c.fixedGradientFn = fresh.fixedGradientFn;
            c.achievedValueFn = fresh.achievedValueFn;
            kept.push_back( c );
        }
        return kept; };
    apiTarget_pH = rebind( otherNode.apiTarget_pH );
    apiTarget_Eh = rebind( otherNode.apiTarget_Eh );
    multi_ptr()->RestoreControlConditions( rebind( otherNode.multi_base->GetControlConditions() ) );
#else
    apiTarget_pH = otherNode.apiTarget_pH;
    apiTarget_Eh = otherNode.apiTarget_Eh;
#endif
    titrEntered_ = otherNode.titrEntered_;
    titrSolved_ = otherNode.titrSolved_;
    dbrTarget_pH = otherNode.dbrTarget_pH;
    dbrTarget_Eh = otherNode.dbrTarget_Eh;
    dbrTargetWarned = otherNode.dbrTargetWarned;
    phaseSplitChecked_ = otherNode.phaseSplitChecked_;   // the same system

    // copy intervals for minimizatiom
    pmm->Pai[0] = CSD->Pval[0]/bar_to_Pa;
    pmm->Pai[1] = CSD->Pval[CSD->nPp-1]/bar_to_Pa;
    pmm->Pai[2] = getStep( pmm->Pai, CSD->nPp )/bar_to_Pa;//(pmp->Pai[1]-pmp->Pai[0])/(double)dCH->nPp;
    pmm->Pai[3] = CSD->Ptol/bar_to_Pa;

    pmm->Tai[0] = CSD->TKval[0]-C_to_K;
    pmm->Tai[1] = CSD->TKval[CSD->nTp-1]-C_to_K;
    pmm->Tai[2] = getStep( pmm->Tai, CSD->nTp );//(pmp->Tai[1]-pmp->Tai[0])/(double)dCH->nTp;
    pmm->Tai[3] = CSD->Ttol;

    pmm->Fdev1[0] = 0.;
    pmm->Fdev1[1] = 1e-6;   // 24/05/2010 must be copy from GEMS3 structure
    pmm->Fdev2[0] = 0.;
    pmm->Fdev2[1] = 1e-6;

    node_logger->debug("copy constructor...");
}

TNode::~TNode()
{
    clear_ThermoEngine();
    freeMemory();
}

void TNode::allocMemory()
{
    // memory allocation for data bridge structures
    CSD = new DATACH;
    CNode = new DATABR;
    // mem_set( CSD, 0, sizeof(DATACH) );
    dbr_dch_api::datach_reset(CSD);
    // mem_set( CNode, 0, sizeof(DATABR) );
    dbr_dch_api::databr_reset(CNode, 2);

    // allocation internal structures
    internal_multi.reset(new TMultiBase(this));
    multi_base = internal_multi.get();
    multi_base->set_def();
    pmm = multi_base->GetPM();
    atp.reset( new TActivity( CSD, CNode, this ) );
    //    atp->set_def();
    kip.reset( new TKinetics( CSD, CNode, this ) );
    kip->set_def();
}

void TNode::freeMemory()
{
    dbr_dch_api::datach_free(CSD);
    // CSD = 0;
    delete CSD;
    CNode = databr_free(CNode);
}

std::string TNode::system_id() const
{
    return char_array_to_string(multi_ptr()->GetPM()->stkey, EQ_RKLEN);
}

// True if the thermodynamic data can be calculated at TK and P. ThermoFun data have no table limits:
// outside the exported table an info message is written once.
bool  TNode::check_TP( double TK, double P ) const
{
#ifndef NO_THERMOFUN
    if( thermo_engine )
    {
        static std::atomic<bool> told{ false };
        if( !told && !dbr_dch_api::check_TP(CSD, TK, P).empty() && !told.exchange( true ) )
            node_logger->info( "T = {} K, P = {} Pa is outside the exported table (T {} to {} K). ThermoFun calculates the properties. "
                               "Check that its models are valid there. (Shown once.)", TK, P, CSD->TKval[0], CSD->TKval[CSD->nTp-1] );
        return true;
    }
#endif
    return check_TP_table( TK, P );
}

// Checks if given temperature TK and pressure P fit within the interpolation
// intervals of the DATACH lookup arrays (returns true) or not (returns false)
bool  TNode::check_TP_table( double TK, double P ) const
{
    auto error_mesg = dbr_dch_api::check_TP(CSD, TK, P);
    if( !error_mesg.empty() ) {
        ipmlog_file->info("In node {}: {}", CNode->NodeHandle, error_mesg);
        return false;
    }
    return true;
}

void TNode::Get_sMod(int ndx, std::string &sMod)
{
    sMod = char_array_to_string(pmm->sMod[ndx], 8);
}

//-------------------------------------------------------------------------------------------------------------------------------
// (2) Main call for GEM IPM calculations using the input bulk composition, temperature, pressure
//   and metastability constraints provided in the work instance of DATABR structure.
//   Actual calculation will be performed only when dBR->NodeStatusCH == NEED_GEM_SIA (5) or dBR->NodeStatusCH = NEED_GEM_AIA (1).
//   By other values of NodeStatusCH, no calculation will be performed and the status will remain unchanged.
//  In "smart initial approximation" (SIA) mode, the program can automatically switch into the "automatic initial
//  approximation" (AIA) mode and return  OK_GEM_AIA instead of OK_GEM_SIA.
//  Parameter:
//   uPrimalSol  flag to define the mode of GEM smart initial approximation
//               (only if dBR->NodeStatusCH = NEED_GEM_SIA has been set before GEM_run() call).
//               false  (0) -  use speciation and activity coefficients from previous GEM_run() calculation
//               true  (1)  -  use speciation provided in the DATABR memory structure (e.g. after reading the DBR file)
//  Return values:    NodeStatusCH  (the same as set in dBR->NodeStatusCH). Possible values (see "databr.h" file for the full list)
// Defined here, not in ipm_optima.cpp, so a build without USE_OPTIMA_SOLVER still links.
thread_local bool g_optimaLineSearchRetry = false;
thread_local bool g_optimaLSEscapeOff = false;
thread_local bool g_optimaEscRetryNext = false;   // a failed attempt is re-run with the stall escape off (escretry)
thread_local bool g_optimaNetSkipped = false;     // this call skipped the stall net and left it to the escretry re-run
thread_local bool g_netDeferArmed = false;        // pa_OptimaNetDefer armed the re-run (AIA/SIA): only the no-water path skips its net
// Runs a function when the scope ends, also when an error is thrown.
template<class F> struct OnScopeExit { F f; ~OnScopeExit() { f(); } };
template<class F> static OnScopeExit<F> onScopeExit( F f ) { return OnScopeExit<F>{ f }; }

thread_local bool g_optimaCgSeedArmed = false;
thread_local bool g_optimaTargetWarned = false;   // the unusual-target warning is shown once per GEM_run()
thread_local long int g_optimaIterBudget = -1;     // Optima iterations left for this call; -1 = no limit
thread_local long int g_optimaQuickSpare = 0;      // in the quick first try: iterations that the call has left beyond the limit of that try
thread_local long int g_optimaQuickDropped = 0;    // quick-try iterations given up unused (pa_OptimaLevelFinish 2, or a stop before the limit); not charged to the call
thread_local bool g_optimaFixAccept = false;     // Optima takes the full step, clipped to the bounds
// pa_OptimaHydDissolve: the hydrate step ran in this call
thread_local bool g_hydDissolveDone = false;
thread_local OptimaQuickTryWatch g_optimaQuickTry;   // the quick first try's frozen and divergence checks
extern thread_local bool g_aqueousAbsent;
extern thread_local bool g_ipmLevelUsed;   // pa_IpmLevelStart (ipm_main.cpp)
extern thread_local bool g_ipmNoProgArmed;   // pa_IpmNoProgress (ipm_main.cpp)
extern thread_local bool g_ipmNoProgFired;
// Arms pa_IpmNoProgress for one native solve.
struct NoProgArm
{
    explicit NoProgArm( bool on ) { g_ipmNoProgArmed = on; g_ipmNoProgFired = false; }
    ~NoProgArm() { g_ipmNoProgArmed = false; }
};
extern thread_local bool g_ipmLevelOff;
thread_local bool g_optimaPreSolveEmpty = false; // the reduced pre-solve found nothing earlier in this GEM_run()
thread_local long int g_lvlFullCalls = 0;   // pa_OptimaColdLevel / pa_OptimaLevelStart: cold Optima calls past the quick try in this GEM_run()
thread_local bool g_optimaCapCall = false;   // inside a capped Optima call (pa_OptimaCallCap)
thread_local long int g_optimaCapAllowance = 0;   // extra iterations for the repair step once the cap is used up; -1 = used
thread_local bool g_optimaDryRedoCall = false;   // inside the dry-retry redo (pa_OptimaDryRetry)
thread_local bool g_optimaDryFailed = false;     // the dry stop fired and the water-first retry failed
thread_local bool g_finishProvedHigher = false;  // the Optima finish showed that the IPM answer of this call is not the minimum
thread_local bool g_optimaDryOff = false;        // the dry stop and its retry are off for this call
bool TNode::SyncMultiWithDataBr()
{
    bool same = true;
    for( long int i = 0; i < CSD->nDCb && same; i++ )
        same = ( CNode->xDC[i] == pmm->X[ CSD->xdc[i] ] );
    for( long int i = 0; i < CSD->nICb && same; i++ )
        same = ( CNode->uIC[i] == pmm->U[ CSD->xic[i] ] );
    // the bulk too: an answer of a pH/Eh target call carries its own titrated bulk
    for( long int i = 0; i < CSD->nICb && same; i++ )
        same = std::fabs( CNode->bIC[i] - pmm->B[ CSD->xic[i] ] ) <= 1e-12 * std::max( std::fabs( CNode->bIC[i] ), 1e-300 );
    if( same )
        return false;
    unpackDataBr( true );
    for( long int i = 0; i < CSD->nICb; i++ )
        pmm->U[ CSD->xic[i] ] = CNode->uIC[i];
    multi_ptr()->RefreshFromAmounts();
    return true;
}

void TMultiBase::BeginCalculation()
{
    g_optimaTargetWarned = false;
    g_optimaPreSolveEmpty = false;
    g_lvlFullCalls = 0;
    g_hydDissolveDone = false;
}

// Warn once when the system holds more than 1e6 mol of elements, more than the solvers are tested for.
void TNode::WarnIfSystemTooLarge()
{
    const double bigLimit = 1e6;
    double total = 0., largest = 0.;
    long int iLargest = -1;
    for( long int i = 0; i < CSD->nICb; i++ )
    {
        if( CSD->ccIC[ IC_xDB_to_xCH( i ) ] == IC_CHARGE ) continue;
        total += CNode->bIC[i];
        if( CNode->bIC[i] > largest ) { largest = CNode->bIC[i]; iLargest = i; }
    }
    if( total > bigLimit )
    {
        native_trace_decide( "bigsystem total=%.3e limit=%.3e", total, bigLimit );
        static thread_local bool bigWarned = false;
        if( !bigWarned && iLargest >= 0 )
            node_logger->warn( "GEM_run(): the system holds {:.3g} mol of elements ({:.3g} mol of {}), more than the {:.3g} mol "
                               "the solvers are tested for; the answer may be inaccurate", total, largest,
                               CSD->ICNL[ IC_xDB_to_xCH( iLargest ) ], bigLimit );
        bigWarned = true;
    }
}

// The solvers need a positive amount of each element. The last entry (the charge) is not checked.
std::string TNode::BulkAmountError() const
{
    const double minB = multi_ptr()->base_param()->DB;
    std::string list;
    for( long int i = 0; i < CSD->nICb-1; i++ )
    {
        if( CNode->bIC[i] >= minB )
            continue;
        if( !list.empty() )
            list += ", ";
        list += CSD->ICNL[ IC_xDB_to_xCH( i ) ] + " = "
              + fmt::format( "{:g}", CNode->bIC[i] ) + " mol";
    }
    if( list.empty() )
        return FixedAmountError();
    return fmt::format( "The amount of an element is zero, negative or too small: {}. The solvers need at least "
                        "{:g} mol (pa_DB) of each element. Set a small positive amount, for example 1e-9 mol, "
                        "or remove the element and its species from the system.", list, minB );
}

// pa_FixedAmountCheck: with a pH and an Eh target, the activities of H+ and of the electron give the pressures of H2 and O2 over
// water. Above the total pressure the gas would form without end and use up the water, so no solve can reach the target.
// A limit is used only if the gas can form: a species without an upper limit, in an ideal gas phase or at up to 10 bar.
std::string TNode::EhTargetError() const
{
#ifdef USE_OPTIMA_SOLVER
    if( !( multi_ptr()->base_param()->FixedAmountCheck > 0 ) || !modeUsesTargets( CNode->NodeStatusCH ) || CNode->dt > 0. )
        return "";
    double pH = NAN, Eh = NAN;
    for( const auto& c : multi_ptr()->GetControlConditions() )
    {
        if( c.name == "pH" ) pH = c.target;
        else if( c.name == "Eh" ) Eh = c.target;
    }
    const double TK = CNode->TK, Pbar = CNode->P / bar_to_Pa;
    if( !std::isfinite( pH ) || !std::isfinite( Eh ) || CSD->ccPH[0] != PH_AQUEL || !( TK > 0. ) || !( Pbar > 1e-5 )
        || ( pmm->YOF && pmm->YOF[0] != 0. ) )
        return "";
    const long int N = CSD->nIC, iH = IC_name_to_xCH( "H" ), iO = IC_name_to_xCH( "O" ), jH = DC_name_to_xCH( "H+" ), jW = pmm->LO;
    if( iH < 0 || iO < 0 || jH < 0 || jW < 0 || jW >= CSD->nDCinPH[0] )
        return "";
    // the gas species with two atoms of the element and nothing else
    auto gasOf = [&]( long int iEl ) -> long int {
        for( long int k = 0, j0 = 0; k < CSD->nPS; j0 += CSD->nDCinPH[k], k++ )
        {
            if( CSD->ccPH[k] != PH_GASMIX && CSD->ccPH[k] != PH_FLUID ) continue;
            if( pmm->YOF && pmm->YOF[k] != 0. ) continue;   // an energy added to the phase moves the limit
            if( pmm->sMod[k][SPHAS_TYP] != SM_IDEAL && Pbar > 10. ) continue;
            for( long int j = j0; j < j0 + CSD->nDCinPH[k]; j++ )
            {
                bool only = CSD->A[ iEl + j*N ] == 2.;
                for( long int i = 0; i < N && only; i++ ) only = i == iEl || CSD->A[ i + j*N ] == 0.;
                if( !only ) continue;
                const long int jDB = DC_xCH_to_xDB( j );
                if( ( jDB >= 0 ? CNode->dul[jDB] : pmm->DUL[j] ) >= 1e6 ) return j;
            }
        }
        return -1; };
    const long int jH2 = gasOf( iH ), jO2 = gasOf( iO );
    if( jH2 < 0 && jO2 < 0 )
        return "";
    // potentials in RT units; the electron potential is Eh over volt (the scale of the Eh target)
    const double volt = 0.000086 * TK, muH = InputG0RT( jH ) - pH * std::log( 10. ), muW = InputG0RT( jW ), lnP = std::log( Pbar );
    const double low = jH2 < 0 ? NAN : volt * ( muH - 0.5 * ( InputG0RT( jH2 ) + lnP ) );
    const double high = jO2 < 0 ? NAN : volt * ( muH + 0.25 * ( InputG0RT( jO2 ) + lnP ) - 0.5 * muW );
    // The lower limit does not depend on the water activity. The upper one does: O2 can use up water until a brine is left, so
    // a target above it can still be reached. It is refused only where the water activity would be below 0.001.
    const bool tooLow = Eh < low - 2e-4, tooHigh = Eh > high - 0.5 * volt * std::log( 1e-3 );
    if( !tooLow && !tooHigh )
        return "";
    native_trace_decide( "ehwindow pH=%g Eh=%g low=%.5f high=%.5f", pH, Eh, low, high );
    std::string range;
    if( std::isfinite( low ) ) range += fmt::format( "from {:.3f} V", low );
    if( std::isfinite( high ) ) range += fmt::format( "{}to {:.3f} V", range.empty() ? "" : " ", high );
    return fmt::format( "The Eh target {:g} V cannot be reached at pH {:g}: water is not stable there. {} would form at more than the "
                        "total pressure of {:.3g} bar and use up the water. At this pH, temperature ({:.1f} C) and pressure, Eh can be {}. "
                        "Choose a target in this range.", Eh, pH, tooLow ? "H2 gas" : "O2 gas", Pbar, TK - C_to_K, range );
#else
    return "";
#endif
}

bool TwoPhaseSimplexMinSum( long int nRows, long int nCols, const std::function<double(long int,long int)>& a, const double* b,
                            std::vector<double>& xOut, const double* cost, double* yOut, double* noSolution );   // ipm_level.cpp

// pa_FixedAmountCheck: every element needs a species that is switched on.
std::string TNode::NoSpeciesError() const
{
    if( !( multi_ptr()->base_param()->FixedAmountCheck > 0 ) || CNode->dt > 0. )
        return "";
    std::string list;
    for( long int i = 0; i < CSD->nIC; i++ )
    {
        if( CSD->ccIC[i] == IC_CHARGE )
            continue;
        bool found = false;
        for( long int j = 0; j < CSD->nDC && !found; j++ )
            if( CSD->A[ j * CSD->nIC + i ] != 0. )
            {
                const long int jb = DC_xCH_to_xDB( j );
                found = ( jb >= 0 ? CNode->dul[jb] : pmm->DUL[j] ) > 0.;
            }
        if( !found )
            list += ( list.empty() ? "" : ", " ) + trace_safe_name( CSD->ICNL[i] );
    }
    if( list.empty() )
        return "";
    native_trace_decide( "nospecies elements=%s", list.c_str() );
    return fmt::format( "Every species with {} is switched off (upper limit 0) or missing, so no phase can take this amount. "
                        "Switch on a species with it, or remove the element.", list );
}

// pa_FixedAmountCheck, after a failed attempt: can any mix of the species that are switched on hold the element amounts?
// A linear program answers this. Its "no" comes with a proof, a combination of the elements that no species has above zero
// but the bulk has. The proof is checked here, so a rounding error cannot reject a system. Species limits above zero are not used.
std::string TNode::ImpossibleInputError() const
{
    if( !( multi_ptr()->base_param()->FixedAmountCheck > 0 ) || CNode->dt > 0. || CSD->nICb != CSD->nIC
        || !multi_ptr()->GetControlConditions().empty() )
        return "";
    long int freeO = -1;   // oxygen, if the solver may add an O2 target: then it can supply or take oxygen
#ifdef USE_OPTIMA_SOLVER
    if( !multi_ptr()->NoWaterO2Species().empty() )
        for( long int i = 0; i < CSD->nIC && freeO < 0; i++ )
            if( trace_safe_name( CSD->ICNL[i] ) == "O" )
                freeO = i;
#endif
    std::vector<long int> on;
    for( long int j = 0; j < CSD->nDC; j++ )
    {
        const long int jb = DC_xCH_to_xDB( j );
        if( ( jb >= 0 ? CNode->dul[jb] : pmm->DUL[j] ) > 0. )
            on.push_back( j );
    }
    const long int n = CSD->nIC;
    std::vector<double> b( (size_t)n ), x, y( (size_t)n, 0. );
    double total = 0.;
    for( long int i = 0; i < n; i++ )
    {
        const long int ib = IC_xCH_to_xDB( i );
        b[(size_t)i] = CNode->bIC[ib];   // the charge too: the solver balances the charge that was entered
        total += std::fabs( b[(size_t)i] );
    }
    if( !( total > 0. ) )
        return "";
    // the linear program works with absolute tolerances, so the amounts of a system below 1 mol are scaled to a total of 1 mol
    const double unit = std::min( 1., total );
    if( unit < 1. )
        for( double& v : b ) v /= unit;
    const long int nOn = (long int)on.size(), nCol = nOn + ( freeO >= 0 ? 2 : 0 );
    auto a = [&]( long int i, long int c ) {
        return c < nOn ? CSD->A[ on[(size_t)c] * CSD->nIC + i ] : ( i != freeO ? 0. : c == nOn ? 1. : -1. ); };
    if( TwoPhaseSimplexMinSum( n, nCol, a, b.data(), x, nullptr, nullptr, y.data() ) )
        return "";
    double yMax = 0., gain = 0., size = 0., slack = 0.;
    for( double v : y ) yMax = std::max( yMax, std::fabs( v ) );
    if( !( yMax > 0. ) )
        return "";   // no proof: the linear program stopped for another reason
    for( long int i = 0; i < n; i++ )
    {
        y[(size_t)i] /= yMax;
        gain += y[(size_t)i] * b[(size_t)i];
        size += std::fabs( y[(size_t)i] * b[(size_t)i] );
    }
    for( long int c = 0; c < nCol; c++ )
    {
        double s = 0.;
        for( long int i = 0; i < n; i++ ) s += y[(size_t)i] * a( i, c );
        slack = std::max( slack, s );
    }
    const bool proven = slack < 1e-7 && gain > 1e-6 * size + slack * total / unit;
    native_trace_decide( "impossibleinput proven=%d gain=%.3e slack=%.1e", proven ? 1 : 0, gain, slack );
    if( !proven )
        return "";
    std::string much, little;
    for( long int i = 0; i < n; i++ )
    {
        if( std::fabs( y[(size_t)i] ) < 1e-6 || ( CSD->ccIC[i] == IC_CHARGE && b[(size_t)i] == 0. ) )
            continue;
        std::string& l = y[(size_t)i] > 0. ? much : little;
        l += ( l.empty() ? "" : ", " ) + trace_safe_name( CSD->ICNL[i] );
    }
    return fmt::format( "No mix of the species that are switched on can hold these element amounts: {:.3g} mol too much of {}{}{}. "
                        "Check the amounts and the units of the recipe, or switch on a phase that can take the rest.",
                        gain * unit, much.empty() ? "the elements" : much, little.empty() ? "" : " for the available ", little );
}

// pa_FixedAmountCheck: a surface phase needs a species of the solid that carries the surface: it gives the mass and the area.
// Without it the phase cannot form, and the solver would lose its sites or not end. Its species are left out of the call.
// Several models of one surface (they share site elements that no other phase has) only get a warning.
std::string TNode::SurfacePhaseError( std::vector<long int>& off ) const
{
    off.clear();
    if( !( multi_ptr()->base_param()->FixedAmountCheck > 0 ) )
        return "";
    struct Surface { long int k, j0; };
    std::vector<Surface> bare, whole;
    for( long int k = 0, j0 = 0; k < CSD->nPH; j0 += CSD->nDCinPH[k], k++ )
    {
        if( CSD->ccPH[k] != PH_SORPTION )
            continue;
        const long int jEnd = j0 + CSD->nDCinPH[k];
        bool carrier = false, sites = false, fixed = false;
        for( long int j = j0; j < jEnd; j++ )
        {
            const long int jb = DC_xCH_to_xDB( j );
            const char cls = CSD->ccDC[j];
            const bool on = ( jb >= 0 ? CNode->dul[jb] : pmm->DUL[j] ) > 0.;
            if( cls == DC_SUR_CARRIER || cls == DC_SUR_MINAL || cls == DC_PEL_CARRIER )
                carrier = carrier || on;
            else
                sites = sites || on;
            fixed = fixed || ( jb >= 0 ? CNode->dll[jb] : pmm->DLL[j] ) > 0.;
        }
        if( sites && carrier )
            whole.push_back( { k, j0 } );
        else if( sites && !fixed )
            bare.push_back( { k, j0 } );
    }
    auto phaseName = [&]( long int k ) { return trace_safe_name( CSD->PHNL[k] ); };
    // true if a species of the range holds element i
    auto holds = [&]( const Surface& s, long int i ) {
        for( long int j = s.j0; j < s.j0 + CSD->nDCinPH[s.k]; j++ )
            if( CSD->A[ j * CSD->nIC + i ] != 0. )
                return true;
        return false;
    };

    static std::atomic<bool> modelsShown{ false };
    if( whole.size() > 1 && GemsSettings::surface_phase_warning && !modelsShown )
    {
        std::vector<char> elsewhere( CSD->nIC, 0 );   // elements that a species outside the surface phases holds
        for( long int k = 0, j0 = 0; k < CSD->nPH; j0 += CSD->nDCinPH[k], k++ )
            if( CSD->ccPH[k] != PH_SORPTION )
                for( long int i = 0; i < CSD->nIC; i++ )
                    if( !elsewhere[i] && holds( { k, j0 }, i ) )
                        elsewhere[i] = 1;
        for( size_t a = 0; a < whole.size() && !modelsShown; a++ )
            for( size_t b = a + 1; b < whole.size() && !modelsShown; b++ )
                for( long int i = 0; i < CSD->nIC; i++ )
                {
                    if( elsewhere[i] || CSD->ccIC[i] == IC_CHARGE || !holds( whole[a], i ) || !holds( whole[b], i ) )
                        continue;
                    if( modelsShown.exchange( true ) )
                        break;
                    native_trace_decide( "surfacemodels phase=%s other=%s", phaseName( whole[a].k ).c_str(), phaseName( whole[b].k ).c_str() );
                    node_logger->warn( "Surface phases {} and {} both hold {}, which no other phase has. If they are two models of the same surface, the solver "
                                       "takes the one with the lower energy, can be slow or can fail. Try: switch off all but one of them. "
                                       "(Shown once. To switch this warning off, set \"surface-phases\": false in the section \"warnings\" "
                                       "of gems3k-config.json.)", phaseName( whole[a].k ), phaseName( whole[b].k ), trace_safe_name( CSD->ICNL[i] ) );
                    break;
                }
    }

    if( bare.empty() )
        return "";
    std::string phases;
    std::vector<char> out( CSD->nDC, 0 );
    for( const auto& s : bare )
    {
        phases += ( phases.empty() ? "" : ", " ) + phaseName( s.k );
        for( long int j = s.j0; j < s.j0 + CSD->nDCinPH[s.k]; j++ )
        {
            out[j] = 1;
            off.push_back( j );
        }
    }
    // an element of these phases must have another species that is switched on
    std::string lost;
    for( long int i = 0; i < CSD->nIC; i++ )
    {
        if( CSD->ccIC[i] == IC_CHARGE || std::none_of( bare.begin(), bare.end(), [&]( const Surface& s ) { return holds( s, i ); } ) )
            continue;
        bool other = false;
        for( long int j = 0; j < CSD->nDC && !other; j++ )
        {
            const long int jb = DC_xCH_to_xDB( j );
            other = !out[j] && CSD->A[ j * CSD->nIC + i ] != 0. && ( jb >= 0 ? CNode->dul[jb] : pmm->DUL[j] ) > 0.;
        }
        if( !other )
            lost += ( lost.empty() ? "" : ", " ) + trace_safe_name( CSD->ICNL[i] );
    }
    native_trace_decide( "surfacecarrier off=%s lost=%s", phases.c_str(), lost.empty() ? "none" : lost.c_str() );
    if( !lost.empty() )
        return fmt::format( "Surface phase without the solid that carries the surface: {}. No other phase can take {}. "
                            "Add the solid (its element and species) to the system, or remove these elements.", phases, lost );
    static std::atomic<bool> bareShown{ false };
    if( GemsSettings::surface_phase_warning && !bareShown.exchange( true ) )
        node_logger->warn( "Surface phase without the solid that carries the surface: {}. It has no mass and no area, so it is left out "
                           "of the calculation. Try: add the solid (its element and species) to the system, or switch the phase off. "
                           "(Shown once. To switch this warning off, set \"surface-phases\": false in the section \"warnings\" "
                           "of gems3k-config.json.)", phases );
    return "";
}

// pa_FixedAmountCheck: the lower limits of the species must not need more of an element than the bulk holds
std::string TNode::FixedAmountError() const
{
    if( !( multi_ptr()->base_param()->FixedAmountCheck > 0 ) )
        return "";
    // a pH or Eh target adds a titrant, which can supply the element: the solver decides then
    if( !multi_ptr()->GetControlConditions().empty() )
        return "";
    const double minB = multi_ptr()->base_param()->DB;
#ifdef USE_OPTIMA_SOLVER
    // pa_NoWaterLogO2: a system without water and with a free redox level gets an O2 target in the solver, which can supply oxygen.
    // Whether the level is free depends on this call's bulk, which the solver has not read yet: so oxygen is left to the solver
    // whenever the target can apply to this system.
    bool o2Auto = false;
    if( CNode->NodeStatusCH != NEED_GEM_ROP )   // ROP (Reaktoro settings) never adds the O2 target
    {
        // any O2 species that this call leaves switched on: its upper limit from the node input if the species is in it,
        // else the loaded value (no call changes it)
        for( const long int jO2 : multi_ptr()->NoWaterO2Species() )
        {
            const long int jb = DC_xCH_to_xDB( jO2 );
            const double dul = jb >= 0 ? CNode->dul[jb] : multi_ptr()->GetPM()->DUL[jO2];
            if( dul > 0. ) { o2Auto = true; break; }
        }
    }
#else
    const bool o2Auto = false;
#endif
    std::string list;
    for( long int i = 0; i < CSD->nICb; i++ )
    {
        const long int ich = IC_xDB_to_xCH( i );
        if( CSD->ccIC[ich] == IC_CHARGE )
            continue;
        if( o2Auto )
        {
            std::string nm = CSD->ICNL[ich];
            nm.erase( nm.find_last_not_of( " \t" ) + 1 );
            if( nm == "O" )
                continue;   // the solver decides for oxygen
        }
        double need = 0.;
        bool negative = false;
        std::string by;
        for( long int jb = 0; jb < CSD->nDCb && !negative; jb++ )
        {
            const double lo = CNode->dll[jb];
            const long int jch = DC_xDB_to_xCH( jb );
            const double a = CSD->A[ jch * CSD->nIC + ich ];
            if( a < 0. ) negative = true;   // a species that gives the element back: no simple bound, also at a zero limit
            else if( a > 0. && lo > 0. ) { need += a * lo; if( by.empty() ) by = CSD->DCNL[jch]; }
        }
        if( negative || !( need > CNode->bIC[i] * ( 1. + 1e-6 ) + minB ) )
            continue;
        if( !list.empty() )
            list += ", ";
        list += fmt::format( "{} needs {:g} mol, the bulk holds {:g} mol (for example {})", CSD->ICNL[ich], need, CNode->bIC[i], by );
    }
    if( list.empty() )
        return "";
    native_trace_decide( "fixedexcess" );
    return fmt::format( "The lower limits of the species need more of an element than the bulk composition holds: {}. "
                        "No result can meet these limits. Lower the limits or raise the bulk amount.", list );
}

namespace {

// Failed calls in this process, for the report and dump limits (shared by all nodes and threads)
std::atomic<long> g_failedCalls{ 0 };
std::atomic<long> g_badResults{ 0 };   // BAD results without a report

// Plain meaning and tip for each solver error code
struct FailureCodeInfo { const char* code; const char* meaning; const char* tip; };
const FailureCodeInfo kFailureCodes[] = {
    { "E02IPM", "The phase check after the solve found that the mass balance is broken.",
      "Check the species stoichiometry; try the mode AOP or HOP." },
    { "E03IPM", "The first step, which makes the amounts match the bulk composition, failed.",
      "Check for elements with very small amounts; try the mode AOP or HOP." },
    { "E04IPM", "The first step, which makes the amounts match the bulk composition, did not reach the balance limit (pa_DHB).",
      "Set a larger pa_DHB (the default is 1e-13; for example 1e-12), or pa_DT = -6 or lower for trace elements; try the mode AOP or HOP." },
    { "E05IPM", "The first step, which makes the amounts match the bulk composition, did not converge.",
      "Check for elements with very small amounts; try the mode AOP or HOP." },
    { "E06IPM", "The GEMS3K IPM solver did not reach its convergence tolerance (pa_DK) in the iteration limit (pa_IIM).",
      "Raise pa_IIM, or increase pa_DK a little; try the mode AOP or HOP." },
    { "E07IPM", "The system of equations of one step has no unique solution: two elements cannot be told apart.",
      "Look for an element that no present species holds, or for duplicate species. The dump shows the matrix." },
    { "W08IPM", "The phase check could not find a stable set of phases.",
      "Try the mode HOP or AOP, or a cold start." },
    { "W09IPM", "The phase check could not find a stable set of phases.",
      "Try the mode HOP or AOP, or a cold start." },
    { "W14IPM", "The chemical potentials of some elements diverged.",
      "Check the elements named in the message for very small amounts; try the mode AOP." },
    { "E16IPM", "The limits set for some species are not valid.",
      "Check the lower and upper limits (dll, dul) and their codes for the species." },
    { "E17IPM", "The start values for a species with fixed limits are not valid.",
      "Check the limits of the species named in the message." },
    { "E18IPM", "The activity coefficients could not be computed in the warm start.",
      "Use a cold start (AIA or AOP)." },
    { "E21IPM", "The Eh target is outside the stability range of water at the pH target.",
      "Choose an Eh inside the range that the message gives, or change the pH target." },
    { "E22IPM", "A surface phase has no solid that carries the surface, and its elements have no other species.",
      "Add the solid (its element and species) to the system, or remove the elements that the message names." },
    { "E24IPM", "The species that are switched on cannot hold the element amounts, so there is no equilibrium.",
      "Check the amounts and the units of the recipe, and the species that are switched off." },
    { "E20IPM", "The amount of an element is zero, negative or too small.",
      "Set a small positive amount, for example 1e-9 mol, or remove the element and its species." },
    { "W23IPM", "The GEMS3K IPM solver stopped above the minimum of the energy.",
      "Try the mode HOP or AOP." },
    { "W21IPM", "The Optima answer failed the checks of GEMS3K (mass balance, optimality or phase stability).",
      "Try the mode HOP or AIA." },
    { "E90IPM", "The Optima solver did not converge.",
      "Try the mode HOP or AIA, or raise pa_OptimaMaxIters." },
    { "E91IPM", "The Optima solver stopped with an error.",
      "Try the mode HOP or AIA." },
    { "E93IPM", "The pH or Eh target could not be set up for this system.",
      "Check that the system has H, the charge and the species H+." },
};

// Mode name and solver of a status code
// Mode, solver and result kind of a status code, from the named codes (the Optima codes start after T_ERROR_GEM)
struct FailureStatus { const char* mode; const char* solver; bool bad; };
FailureStatus failureStatus( long int st )
{
    struct Row { long int bad, err; FailureStatus info; };
    static const Row rows[] = {
        { BAD_GEM_AIA, ERR_GEM_AIA, { "AIA", "GEMS3K IPM solver, cold start", false } },
        { BAD_GEM_SIA, ERR_GEM_SIA, { "SIA", "GEMS3K IPM solver, warm start", false } },
        { BAD_GEM_AOP, ERR_GEM_AOP, { "AOP", "Optima solver, cold start", false } },
        { BAD_GEM_SOP, ERR_GEM_SOP, { "SOP", "Optima solver, warm start", false } },
        { BAD_GEM_ROP, ERR_GEM_ROP, { "ROP", "Optima solver, reference setup", false } },
        { BAD_GEM_HOP, ERR_GEM_HOP, { "HOP", "GEMS3K IPM solver, then the Optima solver", false } },
        { BAD_GEM_SHP, ERR_GEM_SHP, { "SHP", "GEMS3K IPM solver with warm start, then the Optima solver", false } },
    };
    for( const auto& r : rows )
    {
        if( st == r.err )
            return r.info;
        if( st == r.bad )
            return { r.info.mode, r.info.solver, true };
    }
    return { "?", "", false };
}

} // namespace

void TNode::ReportFailure( long int requested, long int st )
{
    const long int number = ++g_failedCalls;
    const FailureStatus fs = failureStatus( st );
    const bool isBad = fs.bad;
    const std::string modeName = fs.mode, solver = fs.solver;

    std::string r = fmt::format( "GEMS3K failure report {} (failed calls in this run)\n", number );
    if( st == T_ERROR_GEM )
        r += fmt::format( "Status {} (T_ERROR_GEM): terminal error, no result. Requested mode: {}.\n", st, requested );
    else if( isBad )
        r += fmt::format( "Status {} (BAD_GEM_{}): a result is returned, but it is not fully trusted. Mode {} ({}).\n",
                          st, modeName, modeName, solver );
    else
        r += fmt::format( "Status {} (ERR_GEM_{}): no result. Mode {} ({}). The values in the node are not an answer: "
                          "they are the inputs or the values of an earlier call.\n", st, modeName, modeName, solver );

    std::string msg = ipmlog_error;
    if( msg.empty() && pmm && pmm->errorCode[0] )
        msg = char_array_to_string( pmm->errorCode, 100 ) + " " + char_array_to_string( pmm->errorBuf, 1024 );
    const FailureCodeInfo* info = nullptr;
    std::string code;
    for( size_t p = 0; p + 6 <= msg.size(); p++ )
    {
        if( ( msg[p] == 'E' || msg[p] == 'W' ) && isdigit( (unsigned char)msg[p+1] ) && isdigit( (unsigned char)msg[p+2] )
            && msg.compare( p + 3, 3, "IPM" ) == 0 )
        {
            code = msg.substr( p, 6 );
            break;
        }
    }
    for( const auto& c : kFailureCodes )
        if( code == c.code )
            info = &c;
    if( !code.empty() )
        r += "Error code: " + code + "\n";
    r += "Message: " + ( msg.empty() ? std::string( "(the solver gave no message)" ) : msg ) + "\n";
    if( isBad )
    {
        if( msg.find( "Optima leg failed after a successful native solve" ) != std::string::npos )
            r += "Answer: from the GEMS3K IPM solver, which converged. The Optima part that ran after it failed, so it did not confirm the answer.\n";
        else
            r += "Answer: it did not pass every check of GEMS3K. See the message.\n";
    }
    // the modes to try next, never the mode that failed
    std::string otherModes;
    if( modeName == "SIA" || modeName == "SOP" || modeName == "SHP" )
        otherModes = "a cold start (AIA or AOP)";
    else if( modeName == "AIA" )
        otherModes = "the mode AOP or HOP";
    else if( modeName == "HOP" )
        otherModes = "the mode AIA or AOP";
    else if( modeName == "AOP" || modeName == "ROP" )
        otherModes = "the mode HOP or AIA";
    bool modesShown = false;
    if( info )
    {
        r += std::string( "Meaning: " ) + info->meaning + "\n";
        if( msg.find( "Try:" ) == std::string::npos )
        {
            std::string tip = info->tip;
            for( const std::string modes : { "the mode HOP or AOP, or a cold start", "the mode HOP or AOP", "the mode AOP or HOP",
                                             "the mode HOP or AIA", "the mode AOP" } )
            {
                const size_t at = tip.find( modes );
                if( at == std::string::npos || otherModes.empty() )
                    continue;
                tip.replace( at, modes.size(), otherModes );
                modesShown = true;
                break;
            }
            r += "Try: " + tip + "\n";
        }
    }
    // an input error is not helped by another mode
    const bool inputError = code == "E16IPM" || code == "E17IPM" || code == "E20IPM" || code == "E21IPM" || code == "E22IPM" || code == "E24IPM" || code == "E93IPM";
    if( !inputError && !modesShown && !otherModes.empty() )
        r += "Also try: " + otherModes + ".\n";
    // elements below the Optima floor amount: their dual is not fixed, which can make a finish or rescue by Optima fail
    if( !multi_ptr()->subFloorNote.empty() )
        r += "Also check: " + multi_ptr()->subFloorNote + "\n";

    r += fmt::format( "Conditions: T = {:g} K, P = {:g} bar.\n", CNode->TK, CNode->P / bar_to_Pa );
    const TMultiBase::HopLegSplit& hop = multi_ptr()->hop_split;
    if( ( modeName == "HOP" || modeName == "SHP" ) && hop.valid )
        r += fmt::format( "Iterations of the last attempt: GEMS3K IPM solver {} (mass balance refinement {}, IPM {}), Optima solver {}.\n",
                          hop.fiaNative + hop.ipmNative, hop.fiaNative, hop.ipmNative, hop.fiaOptima + hop.ipmOptima );
    else if( ( modeName == "AOP" || modeName == "SOP" || modeName == "ROP" ) && pmm->ITF == 0 )
        r += fmt::format( "Iterations: {} (Optima solver).\n", pmm->ITG );
    else if( modeName == "HOP" || modeName == "SHP" || modeName == "AOP" || modeName == "SOP" || modeName == "ROP" )
        // the counters can hold iterations of both solvers
        r += fmt::format( "Iterations: {} (all solvers).\n", pmm->ITF + pmm->ITG );
    else
        r += fmt::format( "Iterations: {} (mass balance refinement {}, IPM {}).\n", pmm->ITF + pmm->ITG, pmm->ITF, pmm->ITG );
    if( isBad && CNode->rMB )
    {
        // the elements with the largest relative difference, with the amounts in mol
        std::vector<std::pair<double, long int>> worst;
        for( long int i = 0; i < CSD->nICb; i++ )
        {
            if( CSD->ccIC[ IC_xDB_to_xCH( i ) ] == IC_CHARGE || CNode->bIC[i] <= 0. || CNode->rMB[i] == 0. )
                continue;
            worst.emplace_back( fabs( CNode->rMB[i] ) / CNode->bIC[i], i );
        }
        std::sort( worst.rbegin(), worst.rend() );
        if( !worst.empty() )
            r += "Mass balance, largest relative differences (input amount, difference = input minus answer, in mol):\n";
        for( size_t w = 0; w < worst.size() && w < 3; w++ )
        {
            const long int i = worst[w].second;
            r += fmt::format( "  {:<8} input {:.6g}, difference {:.3g} (relative {:.3g})\n",
                              CSD->ICNL[ IC_xDB_to_xCH( i ) ], CNode->bIC[i], CNode->rMB[i], worst[w].first );
        }
    }
    r += "Versions at build:" + _GEMIPM_version_stamp + "\n";

    // The dump: the input files of the call and this report with the last system of equations
    if( number <= GemsSettings::failure_dump_max )
    {
        try
        {
            const std::string lst = WriteFailureDump( requested, st, r, number );
            r += "Dump: " + lst + " (a GEMS3K input set; it can be loaded and run again).\n";
        }
        catch( std::exception& e ) { r += std::string( "Dump: not written (" ) + e.what() + ").\n"; }
        catch( TError& e ) { r += "Dump: not written (" + e.mess + ").\n"; }
    }

    lastFailureReport_ = r;
    const long int maxReports = GemsSettings::failure_report_max;
    if( number <= maxReports )
    {
        failureMessage_ = r;
        node_logger->error( "{}", r );
    }
    else if( number == maxReports + 1 )
    {
        failureMessage_ = fmt::format( "GEMS3K: {} failure reports were shown; later failures are not shown. Change the "
                                       "limit with \"report-max\" in the section \"failure\" of gems3k-config.json, or switch "
                                       "the reports off with \"report\": false.", maxReports );
        node_logger->error( "{}", failureMessage_ );
    }
    else
        node_logger->debug( "{}", r );
}

std::string TNode::WriteFailureDump( long int requested, long int st, const std::string& report, long int number )
{
    std::string dir = GemsSettings::failure_dump_directory.empty() ? GemsSettings::data_logger_directory
                                                                   : GemsSettings::failure_dump_directory;
    dir = GemsSettings::expand_home_dir( dir );   // "~/..." is the home directory, not a folder with the name "~"
    if( !dir.empty() && dir.back() != '/' && dir.back() != '\\' )
        dir += "/";
    // local date and time, for example 20261130_173012
    const std::time_t now = std::chrono::system_clock::to_time_t( std::chrono::system_clock::now() );
    std::tm local{};
#ifdef _WIN32
    localtime_s( &local, &now );
#else
    localtime_r( &now, &local );
#endif
    char stamp[32];
    std::strftime( stamp, sizeof( stamp ), "%Y%m%d_%H%M%S", &local );
    // the name says that the set is a failure, of which mode and status
    const std::string base = fmt::format( "gems3k-failure-{}-status{}-{}-{}",
                                          std::string( failureStatus( st ).mode ) == "?" ? "mode" : failureStatus( st ).mode,
                                          st, stamp, number );
    const std::string lstPath = dir + base + "-dat.lst";

    GEMS3KGenerator::IOModes mode = GEMS3KGenerator::f_json;
#ifndef NO_THERMOFUN
    if( thermo_engine )
        mode = GEMS3KGenerator::f_thermofun;
#endif
    GEMS3KGenerator gen( lstPath, 1, mode );
    if( !gen.create_dir() )
        throw std::runtime_error( "cannot create the directory " + gen.get_dir() );

    const std::string setName = current_output_set_name;
    const long int status = CNode->NodeStatusCH;
    struct Restore {
        TNode* n; std::string set; long int st;
        ~Restore() { n->current_output_set_name = set; n->CNode->NodeStatusCH = st; }
    } restore{ this, setName, status };
    current_output_set_name = gen.get_name();

    // each file is checked, so that an incomplete dump is reported as not written
    auto open = []( const std::string& path ) {
        std::fstream f( path, std::ios::out );
        if( !f.good() )
            throw std::runtime_error( "cannot write " + path );
        return f;
    };
    auto close = []( std::fstream& f, const std::string& path ) {
        f.close();
        if( f.fail() )
            throw std::runtime_error( "cannot write " + path );
    };
    std::fstream fLst = open( lstPath );
    fLst << gen.gen_dat_lst_head();
    {
        const std::string path = gen.get_ipm_path();
        std::fstream f = open( path );
        multi_ptr()->write_ipm_format_stream( f, mode, false, false, false, current_output_set_name );
        close( f, path );
    }
    {
        const std::string path = gen.get_dch_path();
        std::fstream f = open( path );
        dbr_dch_api::write_dch_format_stream( current_output_set_name, CSD, f, mode, false, false );
        close( f, path );
    }
#ifndef NO_THERMOFUN
    if( mode >= GEMS3KGenerator::f_thermofun )
    {
        const std::string path = gen.get_thermofun_path();
        std::fstream f = open( path );
        write_ThermoFun_format_stream( f, false );
        close( f, path );
    }
#endif
    // the node data with the requested mode, so that the set runs the same call again
    CNode->NodeStatusCH = requested;
    const std::string dbrName = gen.gen_dbr_file_name( 0, 0 );
    write_dbr_format_file( gen.get_path( dbrName ), mode, false, false, false );
    if( !std::ifstream( gen.get_path( dbrName ) ).good() )
        throw std::runtime_error( "cannot write " + gen.get_path( dbrName ) );
    fLst << " \"" << dbrName << "\"\n";
    close( fLst, lstPath );

    const std::string repPath = dir + base + "-report.txt";
    std::fstream fRep = open( repPath );
    fRep << report;
    fRep << "Dump: " << lstPath << "\n";
    if( requested == NEED_GEM_SIA || requested == NEED_GEM_SOP || requested == NEED_GEM_SHP )
        fRep << "Note: this was a warm start. The node data in the dump hold the values after the failed call, "
                "so a run of the dump starts from other start values.\n";
    const std::string sys = multi_ptr()->LastLinearSystemText();
    const bool hybrid = requested == NEED_GEM_HOP || requested == NEED_GEM_SHP;
    if( hybrid && !sys.empty() )
        fRep << "Note: the matrix below is from the GEMS3K IPM solver, not from the Optima solver. "
                "It does not explain a failure of the Optima part.\n";
    const std::string csv = multi_ptr()->LastLinearSystemCsv();
    if( !csv.empty() )
    {
        const std::string csvPath = dir + base + "-jacobian.csv";
        std::fstream fCsv = open( csvPath );
        fCsv << csv;
        close( fCsv, csvPath );
        fRep << "Jacobian as a table: " << csvPath << "\n";
    }
    fRep << "\n" << ( sys.empty() ? std::string( "No linear system of the GEMS3K IPM solver was built in this call. "
                                                 "For the matrices of the Optima solver, set GEMS3K_OPTIMA_STEPTRACE_FILE "
                                                 "and GEMS3K_OPTIMA_STEPTRACE_HESSIAN.\n" ) : sys );
    close( fRep, repPath );
    return lstPath;
}

// A retry that recovered the answer is a detail (debug level); one that did not stays at the info level
static spdlog::level::level_enum retryLevel( bool recovered )
{
    return recovered ? spdlog::level::debug : spdlog::level::info;
}

// True if the status of a call is a BAD result (a result that did not pass every check) in any mode
static bool callBad( long int st )
{
    return st == BAD_GEM_AIA || st == BAD_GEM_SIA || st == BAD_GEM_AOP || st == BAD_GEM_SOP || st == BAD_GEM_ROP
        || st == BAD_GEM_HOP || st == BAD_GEM_SHP;
}

// True if the status of a call is an OK result in any mode
static bool callOk( long int st )
{
    return st == OK_GEM_AIA || st == OK_GEM_SIA || st == OK_GEM_AOP || st == OK_GEM_SOP || st == OK_GEM_ROP
        || st == OK_GEM_HOP || st == OK_GEM_SHP;
}

// Above this ionic strength (mol/kg) the aqueous phase is far outside the range of any activity model.
// The Optima exact slopes use the same limit. GEMS3K_AD_ICMAX overrides it (tests).
static const double kAqueousIcMax = []{ const char* e = std::getenv( "GEMS3K_AD_ICMAX" ); return e ? std::atof( e ) : 100.; }();

// True if the status of a call is a failure (an error or a bad result) in any mode
static bool callFailed( long int st )
{
    if( st == ERR_GEM_AIA || st == ERR_GEM_SIA || st == BAD_GEM_AIA || st == BAD_GEM_SIA || st == T_ERROR_GEM )
        return true;
#ifdef USE_OPTIMA_SOLVER
    return st == ERR_GEM_AOP || st == ERR_GEM_SOP || st == ERR_GEM_HOP || st == ERR_GEM_SHP || st == ERR_GEM_ROP
        || st == BAD_GEM_AOP || st == BAD_GEM_SOP || st == BAD_GEM_HOP || st == BAD_GEM_SHP || st == BAD_GEM_ROP;
#else
    return false;
#endif
}

// The layers of one call, outermost first: the call cap, the dry redo, then the quick first try and the
// solve with its retries. Each layer calls the next one.
void gems3k_clear_tpd_memo();   // ipm_main.cpp: the phase searches keep their results only within one call
extern thread_local long int g_gemRunDepth;   // ipm_main.cpp

const std::string& TNode::subFloorNote() const
{
    return multi_ptr()->subFloorNote;
}

thread_local bool g_inRescue = false;   // a rescue step runs after a failed call (GEM_run_rescue())

static std::atomic<bool> g_phaseSplitShown{ false };   // the phase-split warning is shown once per process

void TNode::showPhaseSplitWarningAgain()
{
    g_phaseSplitShown = false;
}

// Warns that the present phase k would lower the energy at another composition.
void TNode::WarnPhaseSplit( long int k, double drive )
{
    const std::string name = trace_safe_name( char_array_to_string( pmm->SF[k] + MAXSYMB, MAXPHNAME ) );
    const bool warn = GemsSettings::phase_split_warning && !g_phaseSplitShown.exchange( true );
    native_trace_decide( "phasesplit phase=%s tpd=%.3e warned=%d", name.c_str(), drive, warn ? 1 : 0 );
    if( warn )
    {
        phaseSplitNote_ = "Phase " + name + " is not stable at its composition: a part of it with another composition would lower the energy. "
                          "The result may not be the true equilibrium. Such a phase often splits into two. Try: add a second copy of "
                          "this phase to the project, or check its interaction parameters.";
        node_logger->warn( "{} (Shown once. To switch this warning off, set \"phase-split\": false in the section \"warnings\" "
                           "of gems3k-config.json.)", phaseSplitNote_ );
    }
}

static std::atomic<bool> g_phaseLimitShown{ false };   // the phase-limit warning is shown once per process

// Warns when the answer does not keep an entered limit (amru, amrl) of a solution phase: the solvers use only species limits.
void TNode::CheckPhaseLimits( const std::vector<double>& upper, const std::vector<double>& lower )
{
    for( long int k = 0; k < CSD->nPSb && k < (long int)upper.size(); k++ )
    {
        const double x = CNode->xPH[k];
        const bool above = x > upper[(size_t)k]*( 1. + 1e-6 ) + 1e-12, below = x < lower[(size_t)k]*( 1. - 1e-6 ) - 1e-12;
        if( !above && !below )
            continue;
        const std::string name = trace_safe_name( char_array_to_string( pmm->SF[CSD->xph[k]] + MAXSYMB, MAXPHNAME ) );
        const double limit = above ? upper[(size_t)k] : lower[(size_t)k];
        const bool warn = GemsSettings::phase_limit_warning && !g_phaseLimitShown.exchange( true );
        native_trace_decide( "phaselimit phase=%s amount=%.6e %s=%.6e warned=%d", name.c_str(), x, above ? "amru" : "amrl", limit, warn ? 1 : 0 );
        if( warn )
            node_logger->warn( "The {} limit of phase {} ({:.4g} mol, {} in the node data) has no effect: the result has {:.4g} mol. GEMS3K does not "
                               "limit the total amount of a solution phase. Try: set limits for its species ({}). (Shown once. To switch this warning off, "
                               "set \"phase-limits\": false in the section \"warnings\" of gems3k-config.json.)",
                               above ? "upper" : "lower", name, limit, above ? "amru" : "amrl", x, above ? "dul" : "dll" );
        return;
    }
}

// AIA and SIA: the first OK answer after a system is loaded is tested for a phase that should split into two.
// The test can cost more than a warm call, so it is made once for each loaded system.
void TNode::CheckPhaseSplitOnce( long int requested )
{
    if( phaseSplitChecked_ || !( requested == NEED_GEM_AIA || requested == NEED_GEM_SIA ) || CNode->dt > 0.
        || !GemsSettings::phase_split_warning || g_phaseSplitShown || CalculationCancelled() )
        return;
    phaseSplitChecked_ = true;
    long int k = -1;
    double drive = 0.;
    try
    {
        const bool unstable = multi_ptr()->PresentPhaseUnstable( k, drive );
        native_trace_decide( "phasesplitcheck unstable=%d", unstable ? 1 : 0 );
        if( unstable )
            WarnPhaseSplit( k, drive );
    }
    catch( ... ) {}   // a check only: the answer stays
}

long int TNode::GEM_run( bool uPrimalSol )
{
    struct RunDepth { RunDepth() { g_gemRunDepth++; } ~RunDepth() { g_gemRunDepth--; } } runDepth;
    gems3k_clear_tpd_memo();
    WarnIfSystemTooLarge();
    gemsSettings();   // reads the settings file once, with the failure report settings
    lastFailureReport_.clear();
    failureMessage_.clear();
    multi_ptr()->subFloorNote.clear();
    if( g_gemRunDepth <= 1 ) phaseSplitNote_.clear();   // not in a call inside another one
    multi_ptr()->ForgetLastLinearSystem();
    // A time step without any kinetic phase has no effect: the call runs as with dt = 0, and the caller's dt is
    // given back on every exit. (A transport code can export equilibrium nodes with its time step.)
    struct NoKineticsTimeStep {
        DATABR* c; double dt = 0.; bool on = false;
        NoKineticsTimeStep( DATABR* cn, const MULTI* p ) : c( cn )
        {
            if( c->dt <= 0. || !p ) return;
            // A phase has kinetics if it has parallel reactions or a kinetic model (a model can have no reactions).
            for( long int k = 0; k < p->FI; k++ )
            {
                if( p->LsKin && p->LsKin[k*6] > 0 ) return;
                if( p->kMod && p->kMod[k][0] != KM_UNDEF ) return;
            }
            dt = c->dt; on = true; c->dt = 0.;
            native_trace_decide( "dtnokinetics dt=%g", dt );
        }
        ~NoKineticsTimeStep() { if( on ) c->dt = dt; }
    } noKineticsTimeStep( CNode, pmm );
    const long int requested = CNode->NodeStatusCH;
    ApplyDbrTargets( requested );
    restoreEnteredComposition( requested );
    // The entered limits of the solution phases, for CheckPhaseLimits(): a warm call can overwrite them. Phases with kinetics
    // and calls with a time step are left out, because the rate laws write these limits.
    std::vector<double> phaseUpper, phaseLower;
    if( CNode->dt <= 0. )
        for( long int k = 0; k < CSD->nPSb; k++ )
        {
            const long int kx = CSD->xph[k];
            const bool set = ( CNode->amru[k] < 1e6 || CNode->amrl[k] > 0. )
                             && !( pmm->kMod && kx < pmm->FI && pmm->kMod[kx][0] != KM_UNDEF );
            if( set && phaseUpper.empty() )
            {
                phaseUpper.assign( (size_t)CSD->nPSb, 1e6 );
                phaseLower.assign( (size_t)CSD->nPSb, 0. );
            }
            if( set ) { phaseUpper[(size_t)k] = CNode->amru[k]; phaseLower[(size_t)k] = CNode->amrl[k]; }
        }
    // A calculation request starts with no error message. An element amount below pa_DB is an input error:
    // the call fails at once, without retries.
    const long int errOf[][2] = { { NEED_GEM_AIA, ERR_GEM_AIA }, { NEED_GEM_SIA, ERR_GEM_SIA },
                                  { NEED_GEM_AOP, ERR_GEM_AOP }, { NEED_GEM_SOP, ERR_GEM_SOP },
                                  { NEED_GEM_ROP, ERR_GEM_ROP }, { NEED_GEM_HOP, ERR_GEM_HOP },
                                  { NEED_GEM_SHP, ERR_GEM_SHP } };
#ifdef USE_OPTIMA_SOLVER
    multi_ptr()->hop_split = TMultiBase::HopLegSplit();   // no split of an earlier call is reported for this one
#endif
    // Species left out of this call: their upper limits are zero during the call and come back on every exit.
    struct SpeciesOff {
        TNode* n; std::vector<std::pair<long int, double>> node, multi;
        explicit SpeciesOff( TNode* tn ) : n( tn ) {}
        void set( const std::vector<long int>& off )
        {
            for( long int j : off )
            {
                const long int jb = n->DC_xCH_to_xDB( j );
                if( jb >= 0 ) { node.emplace_back( jb, n->CNode->dul[jb] ); n->CNode->dul[jb] = 0.; }
                multi.emplace_back( j, n->pmm->DUL[j] );
                n->pmm->DUL[j] = 0.;
            }
        }
        ~SpeciesOff()
        {
            for( const auto& v : node ) n->CNode->dul[v.first] = v.second;
            for( const auto& v : multi ) n->pmm->DUL[v.first] = v.second;
        }
    } speciesOff( this );
    for( const auto& e : errOf )
    {
        if( e[0] != requested )
            continue;
        ipmlog_error.clear();   // the message of an earlier call is not reported for this one
        std::string bad = BulkAmountError();
        const bool badBulk = !bad.empty();
        std::string code = "E20IPM: Input: ";
        if( bad.empty() )
        {
            bad = EhTargetError();
            code = "E21IPM: Input: ";
        }
        if( bad.empty() )
        {
            bad = NoSpeciesError();
            code = "E24IPM: Input: ";
        }
        if( bad.empty() )
        {
            std::vector<long int> off;
            bad = SurfacePhaseError( off );
            code = "E22IPM: Input: ";
            if( bad.empty() )
                speciesOff.set( off );
        }
        if( bad.empty() )
            break;
        ipmlog_error = code + bad;
        if( badBulk )
            native_trace_decide( "badbulk" );
        CNode->NodeStatusCH = e[1];
        // no solve ran: the counters of this call are zero
        CNode->IterDone = 0;
        pmm->ITF = pmm->ITG = 0;
        NumIterFIA = NumIterIPM = 0;
        CalcTime = 0.;
        try
        {
            if( GemsSettings::failure_report )
                ReportFailure( requested, e[1] );
            else
                node_logger->error( "GEM_run(): {}", ipmlog_error );
        }
        catch( ... ) {}   // the status is returned even if the message cannot be written
        return CNode->NodeStatusCH;
    }
    long int st = T_ERROR_GEM;
    if( gems3k_timing::enabled() )
        gems3k_timing::acc = gems3k_timing::Acc();   // a call that ended on an error leaves no sums for this one
    {
        gems3k_timing::Scope t( gems3k_timing::Call );
        // A failed attempt is followed by retries: its error goes to the debug level here, and the
        // last error is printed below only if the call ends in failure.
        g_errorsHandledByCaller++;
        try
        {
            const std::vector<double> bBefore( CNode->bIC, CNode->bIC + CSD->nICb );
            st = GEM_run_rescue( uPrimalSol );
            rememberTitration( requested, bBefore );
        }
        catch( TError& e )
        {
            g_errorsHandledByCaller--;
            LogError( e.title, e.mess );
            throw;
        }
        catch( const std::bad_alloc& )
        {
            // out of memory outside the solve itself (for example a copy before a retry): an error status, not a throw
            titrEntered_.clear();   // no titration is remembered, so the next call starts from its own bulk
            titrSolved_.clear();
            try { ipmlog_error = "out of memory"; } catch( ... ) {}
            CNode->NodeStatusCH = T_ERROR_GEM;
            st = T_ERROR_GEM;
        }
        catch( ... )
        {
            g_errorsHandledByCaller--;
            throw;
        }
        g_errorsHandledByCaller--;
    }
    // A result whose aqueous phase is above the ionic strength limit is not physical: an OK status becomes BAD
    if( ( callOk( st ) || callBad( st ) ) && CNode->IC > kAqueousIcMax )
    {
        native_trace_decide( "aqrange IS=%.4e limit=%.4e status=%ld", CNode->IC, kAqueousIcMax, st );
        const std::string why = fmt::format( "the ionic strength of the aqueous phase is {:.3g} mol/kg, above {:g} mol/kg: "
            "the activity model is far outside its range, so the result is not physical", CNode->IC, kAqueousIcMax );
        if( callOk( st ) )
        {
            st += 1;   // the BAD status of the same mode
            CNode->NodeStatusCH = st;
            // the result record was written before this check: this record supersedes its status
            native_trace_decide( "statusfinal status=%ld was=%ld why=aqrange", st, st - 1 );
        }
        ipmlog_error = ipmlog_error.empty() ? why : why + "; " + ipmlog_error;
        node_logger->warn( "GEM_run(): {}", why );
    }
    if( callOk( st ) )
        CheckPhaseSplitOnce( requested );
    if( callOk( st ) || callBad( st ) )
        CheckPhaseLimits( phaseUpper, phaseLower );
    try
    {
        // a call without a result gets a report; a BAD result only with "report-bad"
        if( callFailed( st ) && GemsSettings::failure_report && ( !callBad( st ) || GemsSettings::failure_report_bad ) )
            ReportFailure( requested, st );
        else if( callBad( st ) && GemsSettings::failure_report )
        {
            // one short line for a BAD result; after report-max lines, one notice and then the debug level
            const long int number = ++g_badResults, maxLines = GemsSettings::failure_report_max;
            const std::string line = fmt::format( "GEM_run(): BAD result (status {}, BAD_GEM_{}), not fully trusted: {}", st,
                failureStatus( st ).mode, ipmlog_error.empty() ? std::string( "a check of the result failed" ) : ipmlog_error );
            if( number <= maxLines )
                failureMessage_ = line;
            else if( number == maxLines + 1 )
                failureMessage_ = fmt::format( "GEM_run(): {} BAD results were shown; later BAD results are not shown. "
                    "Change the limit with \"report-max\" in the section \"failure\" of gems3k-config.json.", maxLines );
            if( failureMessage_.empty() )
                node_logger->debug( "{}", line );
            else
                node_logger->error( "{}", failureMessage_ );
        }
        else if( !ipmlog_error.empty() && callFailed( st ) )
            node_logger->error( "{}", ipmlog_error );
    }
    catch( ... ) {}   // the status is returned even if the message cannot be written
    gems3k_timing::flush( requested, st, CNode->IterDone );
    return st;
}

bool TNode::modeUsesTargets( long int mode )
{
#ifdef USE_OPTIMA_SOLVER
    return mode == NEED_GEM_AOP || mode == NEED_GEM_SOP || mode == NEED_GEM_HOP || mode == NEED_GEM_SHP;
#else
    (void)mode;
    return false;
#endif
}

void TNode::restoreEnteredComposition( long int mode )
{
    if( titrSolved_.empty() )
        return;
    const size_t n = titrSolved_.size();
    bool untouched = n == (size_t)CSD->nICb;
    for( size_t i = 0; i < n && untouched; i++ )
        untouched = CNode->bIC[i] == titrSolved_[i];
    if( !untouched )
    {   // the caller set a new composition: nothing to put back
        titrEntered_.clear();
        titrSolved_.clear();
        return;
    }
#ifdef USE_OPTIMA_SOLVER
    if( modeUsesTargets( mode ) && !multi_ptr()->GetControlConditions().empty() )
        return;   // the target is applied again from this composition
#endif
    for( size_t i = 0; i < n; i++ )
        CNode->bIC[i] = titrEntered_[i];
    native_trace_decide( "titration-restore mode=%ld", mode );
    node_logger->info( "The last solve used a pH or Eh target and changed the bulk composition; mode {} does not use "
                       "a target, so the composition that was entered is solved", mode );
    titrEntered_.clear();
    titrSolved_.clear();
}

void TNode::rememberTitration( long int mode, const std::vector<double>& before )
{
#ifdef USE_OPTIMA_SOLVER
    if( !modeUsesTargets( mode ) || multi_ptr()->GetControlConditions().empty() )
        return;
    const size_t n = before.size();
    // a call that starts from the composition an earlier target solve wrote keeps that solve's entered composition
    const bool continuing = titrSolved_.size() == n && std::equal( before.begin(), before.end(), titrSolved_.begin() );
    if( !continuing )
        titrEntered_ = before;
    titrSolved_.assign( CNode->bIC, CNode->bIC + n );
#else
    (void)mode; (void)before;
#endif
}

void TNode::ApplyDbrTargets( long int mode )
{
    auto given = []( double v, const char* name ) {
        if( IsDoubleEmpty( v ) ) return false;
        if( !std::isfinite( v ) )
        {
            node_logger->warn( "The DBR {} target is not a finite number; it is not used", name );
            return false;
        }
        return true; };
    const bool pHgiven = given( CNode->pHtarget, "pH" ), Ehgiven = given( CNode->Ehtarget, "Eh" );
#ifdef USE_OPTIMA_SOLVER
    const bool used = mode == NEED_GEM_AOP || mode == NEED_GEM_SOP || mode == NEED_GEM_HOP || mode == NEED_GEM_SHP;
#else
    const bool used = false;   // without Optima no mode uses targets
    (void)mode;
#endif
    if( ( pHgiven || Ehgiven ) && !used && !dbrTargetWarned )
    {
        node_logger->warn( "The DBR has a pH or Eh target; only the Optima modes (AOP, SOP, HOP, SHP) use it" );
        dbrTargetWarned = true;
    }
    // a target is registered only for a mode that uses it, so the other modes run as without a target
    const bool pH = used && pHgiven, Eh = used && Ehgiven;
#ifdef USE_OPTIMA_SOLVER
    TMultiBase* m = multi_ptr();
    // a DBR target that this call does not use is removed; the target of the same name that the program
    // set (Set_pH_target(), Set_Eh_target()) and the DBR target replaced comes back
    auto expire = [m]( const char* name, bool was, bool now, std::vector<EqControlCondition>& saved ) {
        if( !was || now )
            return;
        std::vector<EqControlCondition> keep;
        for( const auto& c : m->GetControlConditions() )
            if( c.name != name ) keep.push_back( c );
        for( const auto& c : saved ) keep.push_back( c );
        saved.clear();
        m->RestoreControlConditions( keep );
    };
    expire( "pH", dbrTarget_pH, pH, apiTarget_pH );
    expire( "Eh", dbrTarget_Eh, Eh, apiTarget_Eh );
    // keep the program's target of the same name before a DBR target replaces it
    auto keepApi = [m]( const char* name, bool was, bool now, std::vector<EqControlCondition>& saved ) {
        if( was || !now )
            return;
        saved.clear();
        for( const auto& c : m->GetControlConditions() )
            if( c.name == name ) saved.push_back( c );
    };
    keepApi( "pH", dbrTarget_pH, pH, apiTarget_pH );
    keepApi( "Eh", dbrTarget_Eh, Eh, apiTarget_Eh );
    dbrTarget_pH = pH;
    dbrTarget_Eh = Eh;
    if( pH || Eh )
    {
        // the target setters find the H, charge and H+ indices through the node
        TNode* const node0 = m->node1;
        m->node1 = this;
        try {
            if( pH ) m->SetControlCondition_pH( CNode->pHtarget );
            if( Eh ) m->SetControlCondition_Eh( CNode->Ehtarget );
        }
        catch( ... ) { m->node1 = node0; throw; }
        m->node1 = node0;
    }
#endif
}

// An empty DATABR with the sizes of this node; it frees itself.
TNode::DbrCopy TNode::NewNodeData()
{
    DbrCopy c( new DATABR );
    dbr_dch_api::databr_reset( c.get(), 2 );   // sets the array pointers to null before databr_realloc allocates them
    dbr_dch_api::databr_realloc( CSD, c.get() );
    return c;
}

// A copy of the work node data (CNode); it frees itself.
TNode::DbrCopy TNode::CopyNodeData()
{
    DbrCopy c = NewNodeData();
    DATABR* live = CNode;
    CNode = c.get();
    try { databr_copy( live ); }
    catch( ... ) { CNode = live; throw; }
    CNode = live;
    c.parked = floorParkedAmount;
    return c;
}

// Puts a copy back into the work node data, with its phase marks.
void TNode::RestoreNodeData( const DbrCopy& c )
{
    databr_copy( c.get() );
    floorParkedAmount = c.parked;
}

// pa_FailRescue: a call that ends with an error or a bad result is tried again in steps, stopping at the
// first that passes: (1) a cold call solved warm from the node's previous answer, (2) nudged compositions,
// (3) a walk from the node's previous answer to the new composition, (4) looser settings, (5) the other
// solver from the best point so far. Each passing answer comes from a solve at the exact composition with
// the normal settings. With pa_FailRescue = 2, if none passes, the attempt that best balances the
// composition (then lowest G) is returned as a bad result; if
// none balances (or the DATABR lacks species or elements, so balance cannot be shown), the original failure is returned. A kinetic node is finished with this step's kinetic
// limits held fixed, so the kinetics are not applied twice. pa_RescueBudget: after the call has used that many
// iterations, steps 1 to 4 start no new attempt; an attempt that passed still gets its finish, and step 5, the
// other solver, still runs once. DECIDE rescue, rescue-result, rescue-budget.
long int TNode::GEM_run_rescue( bool uPrimalSol )
{
    rescueStep = 0;
    BASE_PARAM* bp = multi_ptr()->base_param();
    const long int requested = CNode->NodeStatusCH;
    const long int level = bp->FailRescue;
    const bool sixModes = requested == NEED_GEM_AIA || requested == NEED_GEM_SIA || requested == NEED_GEM_AOP
                       || requested == NEED_GEM_SOP || requested == NEED_GEM_HOP || requested == NEED_GEM_SHP;
    if( level <= 0 || !sixModes )
        return GEM_run_capped( uPrimalSol );

    auto snap = [this]() {
        return CopyNodeData(); };
    auto isOk = []( long int s ) { return s == OK_GEM_AIA || s == OK_GEM_SIA || s == OK_GEM_AOP || s == OK_GEM_SOP
                                          || s == OK_GEM_HOP || s == OK_GEM_SHP; };
    auto isBad = []( long int s ) { return s == BAD_GEM_AIA || s == BAD_GEM_SIA || s == BAD_GEM_AOP || s == BAD_GEM_SOP
                                           || s == BAD_GEM_HOP || s == BAD_GEM_SHP; };

    DbrCopy D0 = snap();   // the call's inputs
    const long int ITau0 = pmm->ITau, pKMM0 = pmm->pKMM;   // kinetic state before the first attempt
    // A kinetic step changes the grain shape factors, which are not in the node data: a repeat of the step starts from these
    std::vector<double> shape0;
    if( D0->dt > 0. && pmm->PfFact )
        shape0.assign( pmm->PfFact, pmm->PfFact + pmm->FI );
    g_finishProvedHigher = false;
    // The surface models have cut-offs (coverage, potential), so with a trace of sites or with two models of one surface
    // Optima can move between them without end. It gets pa_OptimaSurfaceCap steps; then the GEMS3K IPM solver takes over.
    const long int kSurfaceCap = bp->OptimaSurfaceCap;
    bool surfaceCap = kSurfaceCap > 0 && ( requested == NEED_GEM_AOP || requested == NEED_GEM_SOP ) && D0->dt <= 0. && bp->OptimaCallCap == 0
                      && multi_ptr()->GetControlConditions().empty();
    if( surfaceCap )
    {
        surfaceCap = false;
        for( long int k = 0, j0 = 0; k < CSD->nPS && !surfaceCap; j0 += CSD->nDCinPH[k], k++ )
            if( CSD->ccPH[k] == PH_SORPTION )
                for( long int j = j0; j < j0 + CSD->nDCinPH[k] && !surfaceCap; j++ )
                {
                    const long int jb = DC_xCH_to_xDB( j );
                    surfaceCap = ( jb >= 0 ? CNode->dul[jb] : pmm->DUL[j] ) > 0.;
                }
    }
    struct BudgetOff { bool on; ~BudgetOff() { if( on ) { g_optimaIterBudget = -1; g_optimaCapAllowance = 0; } } };
    long int st;
    bool surfaceStop = false;
    {
        BudgetOff budgetOff{ surfaceCap };
        if( surfaceCap ) { g_optimaIterBudget = kSurfaceCap; g_optimaCapAllowance = 0; }
        st = GEM_run_capped( uPrimalSol );
        surfaceStop = surfaceCap && g_optimaIterBudget == 0;
    }
    // the same solver stops at the same point from a start nearby, so steps 1 to 3 are left out
    bool stopsHigher = g_finishProvedHigher && isBad( st );
    // a warm call may report its outcome under the cold code of its solver, so any bad or error code counts
    const bool isErr = st == ERR_GEM_AIA || st == ERR_GEM_SIA || st == ERR_GEM_AOP || st == ERR_GEM_SOP
                    || st == ERR_GEM_HOP || st == ERR_GEM_SHP;
    if( !isBad( st ) && !isErr )
    {
        D0.reset();
        return st;
    }

    struct InRescue { InRescue() { g_inRescue = true; } ~InRescue() { g_inRescue = false; } } inRescue;
    // An impossible input needs no retries
    if( isErr )
    {
        const std::string impossible = ImpossibleInputError();
        if( !impossible.empty() )
        {
            RestoreNodeData( D0 );
            ipmlog_error = "E24IPM: Input: " + impossible;
            CNode->NodeStatusCH = st;
            CNode->IterDone = pmm->ITF + pmm->ITG;   // the restored inputs hold the count of an earlier call
            return st;
        }
    }

    const long int nIC = CSD->nICb;
    // A pH/Eh target call titrates the bulk: its retries start from the bulk that was entered, and each answer is
    // checked against its own titrated bulk, which it keeps.
    const bool targetCall = !multi_ptr()->GetControlConditions().empty();
    const std::vector<double> b0 = targetCall ? std::vector<double>( D0->bIC, D0->bIC + nIC )
                                              : std::vector<double>( CNode->bIC, CNode->bIC + nIC );
    const bool kinetics = D0->dt > 0.;
    const double dt0 = D0->dt;
    long int stepMode = requested;   // the mode of step 4
    long int warmMode = ( requested == NEED_GEM_AIA || requested == NEED_GEM_SIA ) ? NEED_GEM_SIA
                            : ( requested == NEED_GEM_AOP || requested == NEED_GEM_SOP ) ? NEED_GEM_SOP : NEED_GEM_SHP;
    DbrCopy failed = snap();
    const std::string failedError = ipmlog_error;
    // pH/Eh control results live outside the DATABR, so they are saved with every answer that may be returned
    const std::vector<EqControlCondition> failedCC = multi_ptr()->GetControlConditions();
    long int itf = pmm->ITF, itg = pmm->ITG;
    long int itTotal = isErr ? pmm->ITF + pmm->ITG : CNode->IterDone;
    double seconds = CalcTime;
    long int nAttempts = 0;

    struct Entry { DbrCopy d; double rel; double G; long int step; std::vector<EqControlCondition> cc; bool targetsMet; bool balances; };
    std::vector<Entry> pool;
    auto addToPool = [&]( long int s, long int step ) {
        if( !isOk( s ) && !isBad( s ) )
            return;   // an error leaves no packed answer
        double rel = 0.;
        const std::vector<double> bOwn( CNode->bIC, CNode->bIC + nIC );
        const bool balances = NudgedAnswerBalances( CNode, targetCall ? bOwn : b0, rel );
        // under pH/Eh control an attempt counts only if the answer itself meets every target (a hybrid's BAD answer is
        // native's, while the control record is its Optima leg's, so the record alone cannot tell)
        bool met = true;
        for( const auto& c : multi_ptr()->GetControlConditions() )
        {
            const double tol = c.tolerance > 0. ? c.tolerance : ( c.defaultToleranceFn ? c.defaultToleranceFn() : 1e-3 );
            if( c.name == "pH" ) met = met && fabs( CNode->pH - c.target ) <= tol;
            else if( c.name == "Eh" ) met = met && fabs( CNode->Eh - c.target ) <= tol;
            else met = met && c.targetMet;
        }
        pool.push_back( { snap(), rel, CNode->Gs, step, multi_ptr()->GetControlConditions(), met, balances } ); };
    if( isBad( st ) )
        addToPool( st, 0 );

    // One solve of the current CNode; a kinetic node with frozenBox is solved without the kinetics step,
    // inside the kinetic limits already in CNode.
    auto run = [&]( long int mode, bool primal, bool frozenBox ) {
        const long int ITau = pmm->ITau, pKMM = pmm->pKMM;
        const double kTau = pmm->kTau, kdT = pmm->kdT;
        if( kinetics && frozenBox ) CNode->dt = 0.;
        if( kinetics && !frozenBox )   // repeat this time step, not the next one
        {
            pmm->ITau = ITau0; pmm->pKMM = pKMM0;
            std::copy( shape0.begin(), shape0.end(), pmm->PfFact );
        }
        // the time step and the kinetic counters come back also when the solve throws
        auto kinBack = onScopeExit( [&]() {
            if( kinetics && frozenBox )
            {
                CNode->dt = dt0;
                pmm->ITau = ITau; pmm->pKMM = pKMM; pmm->kTau = kTau; pmm->kdT = kdT;
            } } );
        CNode->NodeStatusCH = mode;
        CNode->IterDone = 0;   // a failed solve does not write it, so a loaded count is not counted again
        const long int s = GEM_run_capped( primal );
        itf += pmm->ITF; itg += pmm->ITG; seconds += CalcTime;
        itTotal += CNode->IterDone > 0 ? CNode->IterDone : pmm->ITF + pmm->ITG;
        nAttempts++;
        return s; };
    auto setB = [&]( const std::vector<double>& b ) {
        for( long int i = 0; i < nIC; i++ ) CNode->bIC[i] = b[(size_t)i]; };
    // The answer now in CNode, finished warm at the exact composition with the normal settings.
    auto finish = [&]( long int step ) {
        setB( b0 );
        const long int s = run( warmMode, true, true );
        addToPool( s, step );
        return isOk( s ); };

    native_trace_quiet( true );
    bool quietOn = true;   // trace output comes back also when a retry throws
    auto quietBack = onScopeExit( [&]() { if( quietOn ) native_trace_quiet( false ); } );
    bool passed = false;
    // pa_RescueBudget: true once the call has used its iterations; no new attempt of steps 1-4 starts then
    bool budgetUsed = false;
    auto overBudget = [&]() {
        if( CalculationCancelled() )
            return true;
        if( !budgetUsed && bp->RescueBudget > 0 && itTotal >= bp->RescueBudget )
        {
            budgetUsed = true;
            native_trace_decide( "rescue-budget it=%ld budget=%ld attempts=%ld", itTotal, bp->RescueBudget, nAttempts );
        }
        return budgetUsed; };

    // Optima used its steps in a system with a surface phase: the GEMS3K IPM solver; if it fails too, Optima without the limit
    if( surfaceStop )
    {
        RestoreNodeData( D0 );
        g_finishProvedHigher = false;
        stepMode = requested == NEED_GEM_AOP ? NEED_GEM_AIA : NEED_GEM_SIA;
        const long int s = run( stepMode, uPrimalSol, false );
        addToPool( s, 5 );
        if( isOk( s ) ) { passed = true; rescueStep = 5; }
        else if( g_finishProvedHigher && isBad( s ) )
        {   // it stopped above the minimum: step 4 with this solver
            stopsHigher = true;
            warmMode = NEED_GEM_SIA;
        }
        else if( !CalculationCancelled() )
        {
            RestoreNodeData( D0 );
            const long int s2 = run( requested, uPrimalSol, false );
            addToPool( s2, 1 );
            if( isOk( s2 ) ) { passed = true; rescueStep = 1; }
            stepMode = requested;
        }
        native_trace_decide( "surfacecap cap=%ld ipm=%ld passed=%d it=%ld", kSurfaceCap, s, passed ? 1 : 0, itTotal );
    }

    // (1) a cold call with a previous answer in its inputs is solved warm from it, as a transport code would
    double xPrev = 0.;
    for( long int jj = 0; jj < CSD->nDCb; jj++ ) xPrev += D0->xDC[jj];
    const bool coldReq = requested == NEED_GEM_AIA || requested == NEED_GEM_AOP || requested == NEED_GEM_HOP;
    if( coldReq && xPrev > 0. && !passed && !stopsHigher && !overBudget() )
    {
        RestoreNodeData( D0 );
        const long int s = run( warmMode, true, false );
        addToPool( s, 1 );
        if( isOk( s ) ) { passed = true; rescueStep = 1; }
        native_trace_decide( "rescue step=1 mode=%ld status=%ld it=%ld", warmMode, s, itTotal );
    }

    // (2) nudged compositions, as pa_ColdRetryNudges: bIC[i] x (1 + s_i k 1e-15), k = +1, -1, +2, -2, ...
    for( long int n = 0; n < bp->ColdRetryNudges && !passed && !stopsHigher && !overBudget(); n++ )
    {
        const double k = ( n % 2 == 0 ? 1. : -1. ) * (double)( n / 2 + 1 );
        RestoreNodeData( D0 );
        for( long int i = 0; i < nIC; i++ )
            CNode->bIC[i] = b0[(size_t)i] * ( 1. + ( ( i % 2 ) ? -1. : 1. ) * k * 1e-15 );
        const long int s = run( requested, uPrimalSol, false );
        long int f = -1;
        if( isOk( s ) )
        {
            addToPool( s, 2 );
            passed = finish( 2 );
            f = CNode->NodeStatusCH;
            if( passed ) rescueStep = 2;
        }
        native_trace_decide( "rescue step=2 attempt=%ld nudge=%+g status=%ld finish=%ld it=%ld", n + 1, k, s, f, itTotal );
    }

    // (3) walk from the bulk the previous answer balances to the new one, in equal warm steps; a failed step
    // is halved, at most three times. A kinetic node walks inside the kinetic limits of the first attempt
    // that produced them, and skips the walk if none did.
    if( !passed && !stopsHigher && !overBudget() && bp->RescueWalkSteps > 0 && CSD->nDCb == CSD->nDC && CSD->nICb == CSD->nIC )
    {
        std::vector<double> bPrev( (size_t)nIC, 0. );
        double xSum = 0.;
        for( long int jj = 0; jj < CSD->nDCb; jj++ ) xSum += D0->xDC[jj];
        for( long int i = 0; i < nIC; i++ )
            for( long int jj = 0; jj < CSD->nDCb; jj++ )
                bPrev[(size_t)i] += CSD->A[ CSD->xdc[jj] * CSD->nIC + CSD->xic[i] ] * D0->xDC[jj];
        double dist = 0.;
        for( long int i = 0; i < nIC; i++ )
            if( CSD->ccIC[ CSD->xic[i] ] != IC_CHARGE )
                dist = std::max( dist, fabs( b0[(size_t)i] - bPrev[(size_t)i] ) / std::max( fabs( b0[(size_t)i] ), 1e-300 ) );
        const DATABR* boxFrom = kinetics ? ( pool.empty() ? nullptr : pool.back().d.get() ) : D0.get();
        if( xSum > 0. && dist > 1e-12 && boxFrom )
        {
            DbrCopy good = snap();
            RestoreNodeData( D0 );
            for( long int jj = 0; jj < CSD->nDCb; jj++ ) { CNode->dul[jj] = boxFrom->dul[jj]; CNode->dll[jj] = boxFrom->dll[jj]; }
            { DATABR* live = CNode; CNode = good.get(); databr_copy( live ); CNode = live; good.parked = floorParkedAmount; }
            double tGood = 0., h = 1. / (double)bp->RescueWalkSteps;
            long int halvings = 0, steps = 0, s = -1;
            while( tGood < 1. && !overBudget() )
            {
                const double t = std::min( 1., tGood + h );
                RestoreNodeData( good );
                std::vector<double> b( (size_t)nIC );
                for( long int i = 0; i < nIC; i++ )
                    b[(size_t)i] = ( t >= 1. ) ? b0[(size_t)i] : bPrev[(size_t)i] + t * ( b0[(size_t)i] - bPrev[(size_t)i] );
                setB( b );
                s = run( warmMode, true, true );
                steps++;
                if( isOk( s ) )
                {
                    tGood = t;
                    { DATABR* live = CNode; CNode = good.get(); databr_copy( live ); CNode = live; good.parked = floorParkedAmount; }
                }
                else if( t >= 1. && isBad( s ) )
                {
                    addToPool( s, 3 );
                    break;
                }
                else if( ++halvings > 3 )
                    break;
                else
                    h *= 0.5;
            }
            if( tGood >= 1. ) { passed = true; rescueStep = 3; }
            good.reset();
            native_trace_decide( "rescue step=3 steps=%ld halvings=%ld reached=%.4f dist=%.3e status=%ld it=%ld",
                                 steps, halvings, tGood, dist, s, itTotal );
        }
        else
            native_trace_decide( "rescue step=3 skipped prev=%d dist=%.3e box=%d", xSum > 0. ? 1 : 0, dist, boxFrom ? 1 : 0 );
    }

    // A kinetic node where no attempt so far produced any result: its kinetic limits are likely not reachable
    // from this composition, which neither looser settings nor the other solver change, so steps 4 and 5 are skipped.
    const bool noResultKinetic = kinetics && pool.empty();
    if( !passed && noResultKinetic )
        native_trace_decide( "rescue skip=4,5 reason=kinetic-no-result attempts=%ld", nAttempts );

    // (4) one solve with looser settings, then the finish with the normal ones.
    if( !passed && !noResultKinetic && !overBudget() )
    {
        RestoreNodeData( D0 );
        TMultiBase::LocalSettings ownSettings( *multi_ptr() );   // the other nodes keep their settings
        BASE_PARAM* bp4 = multi_ptr()->base_param();
        const BASE_PARAM saved = *bp4;
        bp4->DK *= 10.;
        bp4->OptimaTol = 1e-6;
        bp4->OptimaDcFloor = 1e-12;
        bp4->LogBarrierTau = 1e-12;
        const long int s = run( stepMode, uPrimalSol, false );
        *bp4 = saved;
        long int f = -1;
        if( isOk( s ) || isBad( s ) )
        {
            addToPool( s, 4 );   // kept as a candidate in case its finish gives no result
            // the solve confirms the lower energy that the first attempt ended with: this is the answer, and the
            // finish with the normal settings would stop above it again
            double gBefore = HUGE_VAL;
            for( size_t e = 0; e + 1 < pool.size(); e++ )
                if( pool[e].balances ) gBefore = std::min( gBefore, pool[e].G );
            if( stopsHigher && isOk( s ) && pool.back().balances && gBefore < HUGE_VAL
                && pool.back().G <= gBefore + 1e-8 * fabs( gBefore ) )
                passed = true;
            else
                passed = finish( 4 );
            f = CNode->NodeStatusCH;
            if( passed ) rescueStep = 4;
        }
        native_trace_decide( "rescue step=4 status=%ld finish=%ld it=%ld", s, f, itTotal );
    }

    // (5) the other solver, warm at the exact composition from the best balanced answer so far (or from the inputs).
    auto bestIndex = [&]() {
        long int best = -1;
        // a DATABR without every species and element cannot show that an attempt balances, so none is offered
        if( CSD->nDCb != CSD->nDC || CSD->nICb != CSD->nIC )
            return best;
        for( size_t e = 0; e < pool.size(); e++ )
        {
            // the same per-element test as the solve: relative, or also absolute with pa_DT
            if( !pool[e].balances || !pool[e].targetsMet ) continue;
            if( best < 0 || pool[e].G < pool[(size_t)best].G ) best = (long int)e;
        }
        return best; };
    if( !passed && !noResultKinetic && !stopsHigher && !CalculationCancelled() )   // a cancelled call starts no other solver
    {
        std::vector<long int> others;
        // native does not apply pH/Eh control conditions, so a controlled call never goes to it
        const bool controlled = !multi_ptr()->GetControlConditions().empty();
        if( warmMode == NEED_GEM_SIA ) others.push_back( NEED_GEM_SOP );
        else if( warmMode == NEED_GEM_SOP ) { if( !controlled ) others.push_back( NEED_GEM_SIA ); }
        else { if( !controlled ) others.push_back( NEED_GEM_SIA ); others.push_back( NEED_GEM_SOP ); }
        // step 5 runs even when the budget is used: it is one solve per solver, and often the one that passes
        for( long int code : others )
        {
            if( passed ) break;
            const long int other = code;
            const long int bi = bestIndex();
            long int s;
            if( bi >= 0 )
            {
                RestoreNodeData( pool[(size_t)bi].d );
                setB( b0 );   // a target call titrates again from the entered bulk
                s = run( other, true, true );
            }
            else
            {
                RestoreNodeData( D0 );
                s = run( other, uPrimalSol, false );
            }
            addToPool( s, 5 );
            if( isOk( s ) ) { passed = true; rescueStep = 5; }
            native_trace_decide( "rescue step=5 solver=%ld from=%s status=%ld it=%ld", other, bi >= 0 ? "best" : "inputs", s, itTotal );
        }
    }
    native_trace_quiet( false );
    quietOn = false;

    long int result;
    // the status is reported under the mode that ran: without Optima, an Optima mode ran as native AIA or SIA
    long int ranMode = requested;
#ifndef USE_OPTIMA_SOLVER
    if( requested == NEED_GEM_AOP || requested == NEED_GEM_HOP || requested == NEED_GEM_ROP ) ranMode = NEED_GEM_AIA;
    else if( requested == NEED_GEM_SOP || requested == NEED_GEM_SHP ) ranMode = NEED_GEM_SIA;
#endif
    if( passed )
    {
        result = ranMode + 1;
        CNode->NodeStatusCH = result;
        native_trace_run_result( *pmm, requested, result, multi_base );
    }
    else
    {
        const long int bi = ( level >= 2 ) ? bestIndex() : -1;
        if( bi >= 0 )
        {
            RestoreNodeData( pool[(size_t)bi].d );
            multi_ptr()->RestoreControlConditions( pool[(size_t)bi].cc );
            if( !targetCall ) setB( b0 );   // a target answer keeps its own titrated bulk
            CNode->dt = dt0;
            SyncMultiWithDataBr();   // a later warm start begins from the answer returned, not from the last attempt
            result = ranMode + 2;
            CNode->NodeStatusCH = result;
            rescueStep = 6;
            node_logger->warn( "GEM_run(): mode {} failed ({}); every rescue step failed, returned the best balanced attempt "
                               "(mass balance {:.3g} of the tolerance) as a bad result", requested, st, pool[(size_t)bi].rel );
        }
        else
        {
            RestoreNodeData( failed );
            multi_ptr()->RestoreControlConditions( failedCC );
            ipmlog_error = failedError;
            result = st;
            if( isErr ) std::copy( shape0.begin(), shape0.end(), pmm->PfFact );   // no answer: the time step was not made
        }
    }
    native_trace_decide( "rescue-result requested=%ld first=%ld step=%ld status=%ld attempts=%ld pool=%ld it=%ld budget=%d",
                         requested, st, rescueStep, result, nAttempts, (long)pool.size(), itTotal, budgetUsed ? 1 : 0 );
    node_logger->log( passed ? spdlog::level::debug : spdlog::level::info, "GEM_run(): mode {} failed ({}) - rescue: {}", requested, st,
                       passed ? "recovered" : ( rescueStep == 6 ? "best attempt returned" : "still failed" ) );
    if( budgetUsed && !passed )
        node_logger->info( "GEM_run(): the rescue stopped at its iteration limit (pa_RescueBudget = {})", bp->RescueBudget );
    failed.reset();
    D0.reset();
    pmm->ITF = itf; pmm->ITG = itg; NumIterFIA = itf; NumIterIPM = itg;
    CNode->IterDone = itTotal; CalcTime = seconds;
    return result;
}

// pa_OptimaCallCap: an AOP or SOP call gets a whole-call iteration cap. A call that fails with
// the cap used up is re-solved at up to pa_OptimaCapNudges 1e-15 nudges of the bulk
// composition, each with a fresh cap; a nudged answer is finished warm at the exact
// composition. If no nudge solves, the call is run once more without the cap, so the cap
// never loses an answer. DECIDE callcap, capretry, caplast.
long int TNode::GEM_run_capped( bool uPrimalSol )
{
    const BASE_PARAM* capPa = multi_ptr()->base_param();
    const long int cap = optima_call_cap( capPa->OptimaCallCap, pmm->L );
    if( cap > 0 && !g_optimaCapCall && CNode->dt <= 0.
        && ( CNode->NodeStatusCH == NEED_GEM_AOP || CNode->NodeStatusCH == NEED_GEM_SOP ) )
    {
        const long int req = CNode->NodeStatusCH;
        const long int capNudges = capPa->OptimaCapNudges;
        // the cap is lifted on every exit, also when an allocation or a solve throws
        struct CapLift { ~CapLift() { g_optimaIterBudget = -1; g_optimaCapAllowance = 0; g_optimaCapCall = false; } } capLift;
        // the bulk as entered: a failed pH or Eh attempt leaves its titrated bulk in the DATABR
        const std::vector<double> bEntered( CNode->bIC, CNode->bIC + CSD->nICb );
        g_optimaCapCall = true;
        g_optimaIterBudget = cap;
        g_optimaCapAllowance = cap / 2;
        long int st = GEM_run_lowrank_redo( uPrimalSol );
        long int total = CNode->IterDone;
        const bool capHit = ( g_optimaIterBudget == 0 || g_optimaCapAllowance < 0 );
        const bool okFirst = ( st == OK_GEM_AOP || st == OK_GEM_SOP );
        native_trace_decide( "callcap cap=%ld status=%ld it=%ld hit=%d", cap, (long)st, (long)total, capHit ? 1 : 0 );
        if( !okFirst && capHit )
        {
            const long int nIC = CSD->nICb;
            DbrCopy failed = CopyNodeData();
            const std::string failedError = ipmlog_error;
            const std::vector<double>& b0 = bEntered;
            long int result = st;
            bool recovered = false;
            for( long int n = 0; n < capNudges && !recovered; n++ )
            {
                const double k = ( n % 2 == 0 ? 1. : -1. ) * (double)( n / 2 + 1 );
                RestoreNodeData( failed );
                for( long int i = 0; i < nIC; i++ )
                    CNode->bIC[i] = b0[(size_t)i] * ( 1. + ( ( i % 2 ) ? -1. : 1. ) * k * 1e-15 );
                CNode->NodeStatusCH = NEED_GEM_AOP;
                g_optimaIterBudget = cap;
                g_optimaCapAllowance = cap / 2;
                const long int cold = GEM_run_lowrank_redo( uPrimalSol );
                total += CNode->IterDone;
                long int warm = -1;
                if( cold == OK_GEM_AOP )
                {
                    DbrCopy nudgedOk = CopyNodeData();
                    for( long int i = 0; i < nIC; i++ )
                        CNode->bIC[i] = b0[(size_t)i];
                    CNode->NodeStatusCH = NEED_GEM_SOP;
                    g_optimaIterBudget = cap;
                    g_optimaCapAllowance = cap / 2;
                    warm = GEM_run_lowrank_redo( uPrimalSol );
                    total += CNode->IterDone;
                    bool keep = true;
                    if( warm != OK_GEM_SOP && warm != OK_GEM_AOP )
                    {   // keep the nudged answer, reported at the exact composition, if it balances that composition;
                        // a pH or Eh target answer has its own titrated bulk, so it cannot be checked that way and is not kept
                        double worstRel = 0.;
                        keep = multi_ptr()->GetControlConditions().empty() && NudgedAnswerBalances( nudgedOk.get(), b0, worstRel );
                        if( keep )
                        {
                            RestoreNodeData( nudgedOk );
                            for( long int i = 0; i < nIC; i++ )
                                CNode->bIC[i] = b0[(size_t)i];
                            native_trace_decide( "capretry-keepnudged nudge=%+g mb_rel=%.3e", k, worstRel );
                        }
                        else
                            native_trace_decide( "capretry-keepnudged-refused nudge=%+g mb_rel=%.3e", k, worstRel );
                    }
                    if( keep )
                    {
                        result = ( req == NEED_GEM_AOP ) ? OK_GEM_AOP : OK_GEM_SOP;
                        recovered = true;
                    }
                    nudgedOk.reset();
                }
                native_trace_decide( "capretry attempt=%ld nudge=%+g aop=%ld sop=%ld it=%ld",
                                     (long)( n + 1 ), k, (long)cold, (long)warm, (long)total );
            }
            if( !recovered )
            {   // last try: the original call without the cap
                RestoreNodeData( failed );
                for( long int i = 0; i < nIC; i++ )
                    CNode->bIC[i] = b0[(size_t)i];
                CNode->NodeStatusCH = req;
                g_optimaIterBudget = -1;
                g_optimaCapAllowance = 0;
                const long int last = GEM_run_lowrank_redo( uPrimalSol );
                total += CNode->IterDone;
                native_trace_decide( "caplast status=%ld it=%ld", (long)last, (long)total );
                if( last == OK_GEM_AOP || last == OK_GEM_SOP )
                {
                    result = last;
                    recovered = true;
                }
            }
            if( !recovered )
            {
                RestoreNodeData( failed );
                ipmlog_error = failedError;
                result = st;
            }
            CNode->NodeStatusCH = result;
            st = result;
            failed.reset();
            node_logger->info( "GEM_run(): Optima call reached its iteration cap ({}) - retried at nudged compositions"
                               " and without the cap: {}", cap, recovered ? "recovered" : "still failed" );
        }
        CNode->IterDone = total;
        g_optimaIterBudget = -1;
        g_optimaCapAllowance = 0;
        g_optimaCapCall = false;
        return st;
    }
    return GEM_run_lowrank_redo( uPrimalSol );
}

// pa_OptimaDryRetry: if the dry stop fired and the water-first retry failed, the low water may be
// the real answer, so the call is run again with the dry stop and its retry off. DECIDE dryredo.
// pa_OptimaDenseRetry: an Optima-mode answer that is visibly not the minimum (TMultiBase::AnswerNotAtMinimum) is solved again
// cold (SOP as AOP, SHP as HOP) from the same input with pa_OptimaLowRankSolve 0, once; the answer with the lower G is kept,
// with the OK status of the requested mode, otherwise the first one. A warm start would lead back to the same answer.
// Where a phase is about to vanish, the Newton system is nearly singular, and the low-rank and dense steps can reach
// different phase sets.
long int TNode::GEM_run_lowrank_redo( bool uPrimalSol )
{
#ifndef USE_OPTIMA_SOLVER
    return GEM_run_dry_redo( uPrimalSol );
#else
    static thread_local bool inRedo = false;
    const long int req = CNode->NodeStatusCH;
    const BASE_PARAM* bp = multi_ptr()->base_param();
    if( inRedo || CNode->dt > 0. || bp->OptimaDenseRetry <= 0 || bp->OptimaLowRankSolve <= 0
        || !( req == NEED_GEM_AOP || req == NEED_GEM_SOP || req == NEED_GEM_HOP || req == NEED_GEM_SHP )
        || !multi_ptr()->GetControlConditions().empty() )
        return GEM_run_dry_redo( uPrimalSol );
    DbrCopy before = CopyNodeData();
    const long int budget0 = g_optimaIterBudget, allowance0 = g_optimaCapAllowance;
    long int st = GEM_run_dry_redo( uPrimalSol );
    if( !( st == OK_GEM_AOP || st == OK_GEM_SOP || st == OK_GEM_HOP || st == OK_GEM_SHP ) )
        return st;
    long int k = -1; double drive = 0.; bool present = false;
    if( !multi_ptr()->AnswerNotAtMinimum( k, drive, present ) )
        return st;
    const std::string phase = char_array_to_string( pmm->SF[k] + MAXSYMB, MAXPHNAME );
    DbrCopy first = CopyNodeData();
    const auto firstAnswer = multi_ptr()->SaveAnswer();   // the solver's own state of the first answer
    const double G1 = CNode->Gs;
    const long int it1 = CNode->IterDone;
    // the first attempt's time and counters: each attempt starts them from zero
    const double time1 = CalcTime;
    const long int fia1 = NumIterFIA, ipm1 = NumIterIPM;
    RestoreNodeData( before );
    const long int cold = req == NEED_GEM_SOP ? NEED_GEM_AOP : req == NEED_GEM_SHP ? NEED_GEM_HOP : req;
    CNode->NodeStatusCH = cold;
    g_optimaIterBudget = budget0 < 0 ? -1 : std::max( 0L, budget0 - it1 );
    g_optimaCapAllowance = allowance0;
    CNode->IterDone = 0;   // a redo that stops before its result is packed has done no counted work
    CalcTime = 0.; NumIterFIA = 0; NumIterIPM = 0;   // and its own counters start from zero
    long int st2 = -1;
    {
        TMultiBase::LocalSettings ownSettings( *multi_ptr() );   // the other nodes keep their settings
        BASE_PARAM* own = multi_ptr()->base_param();
        const long int lowRank0 = own->OptimaLowRankSolve;
        own->OptimaLowRankSolve = 0;
        inRedo = true;
        auto back = onScopeExit( [own, lowRank0]() { inRedo = false; own->OptimaLowRankSolve = lowRank0; } );
        try { st2 = GEM_run_dry_redo( uPrimalSol ); }
        catch( ... ) { st2 = -1; }
    }
    const double G2 = CNode->Gs;
    const long int it2 = CNode->IterDone;
    const bool accept = ( st2 == OK_GEM_AOP || st2 == OK_GEM_SOP || st2 == OK_GEM_HOP || st2 == OK_GEM_SHP )
                        && G2 < G1 - 1e-8 * std::max( std::fabs( G1 ), 1. );
    if( !accept )
    {
        RestoreNodeData( first );
        multi_ptr()->RestoreAnswer( *firstAnswer );   // also the solver state: the next warm call starts from this answer
        // a cancelled call ends as a failure (verror.h); the amounts of the first answer stay
        if( CalculationCancelled() )
            st = req == NEED_GEM_AOP ? ERR_GEM_AOP : req == NEED_GEM_SOP ? ERR_GEM_SOP : req == NEED_GEM_HOP ? ERR_GEM_HOP : ERR_GEM_SHP;
        CNode->NodeStatusCH = st;
    }
    else
    {   // the OK status of the requested mode
        st = req == NEED_GEM_AOP ? OK_GEM_AOP : req == NEED_GEM_SOP ? OK_GEM_SOP : req == NEED_GEM_HOP ? OK_GEM_HOP : OK_GEM_SHP;
        CNode->NodeStatusCH = st;
    }
    CNode->IterDone = it1 + it2;
    CalcTime += time1; NumIterFIA += fia1; NumIterIPM += ipm1;   // GEM_CalcTime() and GEM_Iterations() count both attempts
    pmm->ITF = NumIterFIA; pmm->ITG = NumIterIPM;
    g_optimaIterBudget = budget0 < 0 ? -1 : std::max( 0L, budget0 - it1 - it2 );
    native_trace_decide( "denseretry phase=%s %s=%.3e cold=%d ok=%d g1=%.10f g2=%.10f status2=%ld it1=%ld it2=%ld", phase.c_str(),
                         present ? "tpd" : "si", drive, cold != req ? 1 : 0, accept ? 1 : 0, G1, G2, (long)st2, (long)it1, (long)it2 );
    if( accept )
        node_logger->debug( "Optima: the answer was not at the minimum ({} {}); solved again without the low-rank step, G lower by {:.3g}",
                            present ? "another composition lowers G for" : "supersaturated absent phase", phase, G1 - G2 );
    // The kept answer still has a present phase that is unstable against another composition: usually it should be two phases
    if( accept && !multi_ptr()->AnswerNotAtMinimum( k, drive, present ) )
        present = false;
    if( present && !CalculationCancelled() )
    {
        WarnPhaseSplit( k, drive );
    }
    return st;
#endif
}

long int TNode::GEM_run_dry_redo( bool uPrimalSol )
{
    if( multi_ptr()->base_param()->OptimaDryRetry && !g_optimaDryRedoCall && !g_optimaDryOff && CNode->dt <= 0.
        && ( CNode->NodeStatusCH == NEED_GEM_AOP || CNode->NodeStatusCH == NEED_GEM_SOP ) )
    {
        const long int req = CNode->NodeStatusCH;
        // the dry-redo flags come back to their values on entry also when a retry throws
        auto dryBack = onScopeExit( [redo0 = g_optimaDryRedoCall, off0 = g_optimaDryOff]() {
            g_optimaDryRedoCall = redo0; g_optimaDryOff = off0; } );
        g_optimaDryRedoCall = true;
        g_optimaDryFailed = false;
        const long int budget0 = g_optimaIterBudget;
        const long int allowance0 = g_optimaCapAllowance;
        long int st = GEM_run_tries( uPrimalSol );
        long int total = CNode->IterDone;
        if( st != OK_GEM_AOP && st != OK_GEM_SOP && g_optimaDryFailed )
        {
            g_optimaIterBudget = budget0 < 0 ? -1 : std::max( 0L, budget0 - total );
            g_optimaCapAllowance = allowance0;
            g_optimaDryOff = true;
            CNode->NodeStatusCH = req;
            st = GEM_run_tries( uPrimalSol );
            total += CNode->IterDone;
            g_optimaDryOff = false;
            native_trace_decide( "dryredo status=%ld it=%ld", (long)st, (long)total );
        }
        CNode->IterDone = total;
        g_optimaIterBudget = budget0 < 0 ? -1 : std::max( 0L, budget0 - total );   // undo the forced stop
        g_optimaDryRedoCall = false;
        return st;
    }
    return GEM_run_tries( uPrimalSol );
}

// The quick first try, then the solve with its retries, then the notes on the answer.
long int TNode::GEM_run_tries( bool uPrimalSol )
{
    const long int requested = CNode->NodeStatusCH;
    const bool kinetics = CNode->dt > 0.;
    TMultiBase::BeginCalculation();
    // pa_OptimaFastFirst > 0: a cold Optima call first tries a quick solve - the full step clipped to the
    // bounds, plain settings and a small iteration cap. Anything but OK sends the call back to its inputs
    // for the normal solve, and both tries' iterations are counted. DECIDE fastfirst.
    long int fastF = 0, fastG = 0;
    double fastSec = 0.;
    bool fastFailed = false;
    // A quick try that ended OK but was set aside: kept, so the full solve's answer can be compared with it.
    DbrCopy fastAnswer;
    double fastAnswerG = 0.;
    bool fastAqAbsent = false;
    const long int fastCap = multi_ptr()->base_param()->OptimaFastFirst;
#ifdef USE_OPTIMA_SOLVER   // the quick try is an Optima solve
    if( requested == NEED_GEM_AOP && !kinetics && fastCap > 0 )
    {
        DbrCopy fastBefore = CopyNodeData();
        TMultiBase::LocalSettings ownSettings( *multi_ptr() );   // the other nodes keep their settings
        BASE_PARAM* bp = multi_ptr()->base_param();
        const BASE_PARAM saved = *bp;
        bp->DG = 1e-5;                  // no rescaling
        bp->OptimaDcFloor = 1e-16;
        bp->LogBarrierTau = 1e-16;
        bp->OptimaLineSearch = 0.;
        bp->OptimaStallWindow = 0;
        bp->OptimaDimReduce = -1;
        bp->OptimaFDHessianDelay = 0;
        const long int budget0 = g_optimaIterBudget;
        g_optimaQuickTry = OptimaQuickTryWatch();
        g_optimaIterBudget = budget0 < 0 ? fastCap : std::min( fastCap, budget0 );
        g_optimaQuickDropped = 0;
        const long int budgetSet = g_optimaIterBudget;
        const long int spareSet = budget0 < 0 ? 1000000 : budget0 - budgetSet;
        g_optimaQuickSpare = spareSet;
        auto noSpare = onScopeExit( []() { g_optimaQuickSpare = 0; } );   // also on a throw
        const long int allowance0 = g_optimaCapAllowance;   // the repair allowance is not for this attempt
        g_optimaCapAllowance = 0;
        g_optimaFixAccept = true;
        g_errorsHandledByCaller++;   // a failed quick try is followed by the full solve
        const long int fast = GEM_run_single( uPrimalSol );
        g_errorsHandledByCaller--;
        const long int borrowed = spareSet - g_optimaQuickSpare;   // iterations beyond the limit of the quick try
        g_optimaQuickSpare = 0;
        g_optimaFixAccept = false;
        g_optimaCapAllowance = allowance0;
        *bp = saved;
        const long int dropped = g_optimaQuickDropped;   // given up unused: still a cut try, but not charged
        g_optimaQuickDropped = 0;
        const long int used = budgetSet - g_optimaIterBudget - dropped;
        // Only a quick try that finished within its cap counts; one cut at the cap goes to the normal solve,
        // unless it ended OK and no missing phase would form (pa_OptimaFastAcceptCut).
        bool fastCut = ( used + dropped >= budgetSet );
        bool screenFailed = false;   // a phase search of the check below stopped on an error
        if( fastCut && fast == OK_GEM_AOP && saved.OptimaFastAcceptCut > 0 )
        {
            long int wk = -1;
            const double worst = multi_ptr()->AbsentPhaseWorstDrive( wk );
            // A mixed phase with a twin copy (a possible miscibility gap): two copies present, or an absent copy with
            // any drive to form, is left to the full solve.
            const std::vector<char> twin = multi_ptr()->PhaseHessianTwins();
            long int twinsPresent = 0;
            double tot = 0., twinDrive = 0.;
            for( long int k = 0; k < pmm->FI; k++ ) tot += pmm->XF[k];
            for( long int k = 0, jb = 0; k < pmm->FIs && k < (long int)twin.size(); jb += pmm->L1[k], k++ )
            {
                if( !twin[(size_t)k] ) continue;
                if( pmm->XF[k] > 1e-9 * tot ) { twinsPresent++; continue; }
                extern thread_local bool g_tpdStrongSearch;
                extern thread_local bool g_tpdTrialThrew;
                std::vector<double> yb;
                g_tpdStrongSearch = true;
                const double td = multi_ptr()->NativeTpdPhase( k, jb, yb );
                g_tpdStrongSearch = false;
                twinDrive = std::min( twinDrive, g_tpdTrialThrew ? -1e300 : td );   // a failed search counts as a drive
            }
            screenFailed = worst <= -1e299 || twinDrive <= -1e299;
            const bool keep = !( worst < -1e-6 ) && twinsPresent < 2 && !( twinsPresent > 0 && twinDrive < -1e-10 );
            native_trace_decide( "fastcutaccept keep=%d worst=%.3e phase=%ld twins=%ld twindrive=%.3e", keep ? 1 : 0, worst, wk,
                                 twinsPresent, twinDrive );
            if( keep ) fastCut = false;
        }
        native_trace_decide( "fastfirst cap=%ld status=%ld it=%ld used=%ld cut=%d", fastCap, (long)fast,
                             (long)( pmm->ITF + pmm->ITG ), used, fastCut ? 1 : 0 );
        if( fast == OK_GEM_AOP && !fastCut )
        {
            g_optimaIterBudget = budget0;
            fastBefore.reset();
            return fast;
        }
        // the quick answer can be compared by energy only at the bulk that was entered (no pH or Eh target)
        // and only when its phase check did not stop on an error
        if( fast == OK_GEM_AOP && !screenFailed && multi_ptr()->GetControlConditions().empty() )
        {
            fastAnswer = CopyNodeData();
            fastAnswerG = CNode->Gs;
            fastAqAbsent = g_aqueousAbsent;
        }
        fastF = pmm->ITF; fastG = pmm->ITG; fastSec = CalcTime; fastFailed = true;
        if( callFailed( fast ) )
        {
            RestoreNodeData( fastBefore );
            const std::string impossible = ImpossibleInputError();
            if( !impossible.empty() )
            {
                ipmlog_error = "E24IPM: Input: " + impossible;
                g_optimaIterBudget = budget0;
                CNode->NodeStatusCH = ERR_GEM_AOP;
                CNode->IterDone = pmm->ITF + pmm->ITG;   // the restored inputs hold the count of an earlier call
                return ERR_GEM_AOP;
            }
        }
        g_optimaIterBudget = budget0 < 0 ? -1 : std::max( 0L, budget0 - used - borrowed );
        RestoreNodeData( fastBefore );
        fastBefore.reset();
        g_hydDissolveDone = false;   // the full solve may try the hydrate step on the restored input
        CNode->NodeStatusCH = requested;
        clearipmLogError();
    }
#endif
    // pa_OptimaLineSearch < 0: an Optima call that fails without the line search is re-run once
    // with it (g_optimaLineSearchRetry). The DATABR is snapshotted before the first attempt; a
    // retry that does not return OK hands the first failure back unchanged. DECIDE lsretry.
    // pa_OptimaLSStallEscape > 0 with the line search on: a failed call is re-run once with the
    // escape off (g_optimaLSEscapeOff), same snapshot/restore. DECIDE escretry.
    const bool optimaReq = !kinetics &&
        ( requested == NEED_GEM_AOP || requested == NEED_GEM_SOP || requested == NEED_GEM_HOP || requested == NEED_GEM_SHP );
    const bool lsRetryArmed = optimaReq && multi_ptr()->base_param()->OptimaLineSearch < 0.;
    // With the line search on, the objective memo is always active, so the legacy retry -
    // escape off and memo off - is armed whenever the line search is on.
    // With pa_OptimaColdRetry = 2 a failed warm call goes straight to the cold retry, so it gets no second warm try.
    const bool warmGoesCold = ( requested == NEED_GEM_SOP || requested == NEED_GEM_SHP )
                              && multi_ptr()->base_param()->OptimaColdRetry == 2;
    const bool escRetryArmed = optimaReq && !lsRetryArmed && !warmGoesCold && multi_ptr()->base_param()->OptimaLineSearch > 0.;
    // pa_OptimaNetDefer: the Optima part of an AIA/SIA call without an aqueous phase also leaves its stall net to a re-run,
    // which happens only when the call fails after skipping the net.
#ifdef USE_OPTIMA_SOLVER
    const bool netDefer = multi_ptr()->base_param()->OptimaNetDefer > 0 && !kinetics && ( requested == NEED_GEM_AIA || requested == NEED_GEM_SIA )
                          && multi_ptr()->base_param()->OptimaLineSearch > 0. && !multi_ptr()->HasAqueousPhase();
#else
    const bool netDefer = false;   // no Optima part in this build
#endif
    DbrCopy lsBefore;
    // a warm SIA call with uPrimalSol = false starts from the solution kept in MULTI, not from the node data: keep that seed too
    const bool keepSeed = !uPrimalSol && requested == NEED_GEM_SIA;
    std::vector<double> seedY, seedX, seedXF, seedYF, seedU, seedLnGam;
    if( lsRetryArmed || escRetryArmed || netDefer )
    {
        lsBefore = CopyNodeData();
        if( keepSeed )
        {
            const long int L = pmm->L, FI = pmm->FI, N = pmm->N;
            seedY.assign( pmm->Y, pmm->Y + L ); seedX.assign( pmm->X, pmm->X + L ); seedLnGam.assign( pmm->lnGam, pmm->lnGam + L );
            seedXF.assign( pmm->XF, pmm->XF + FI ); seedYF.assign( pmm->YF, pmm->YF + FI ); seedU.assign( pmm->U, pmm->U + N );
        }
    }
    // pa_IpmLevelStart: keep the inputs of a call with a native part, in case its start from the leveled solution fails.
    DbrCopy lvlBefore;
    g_ipmLevelUsed = false;
    if( !kinetics && ( requested == NEED_GEM_AIA || requested == NEED_GEM_SIA || requested == NEED_GEM_HOP || requested == NEED_GEM_SHP )
        && multi_ptr()->base_param()->IpmLevelStart > 0 )
    {
        lvlBefore = CopyNodeData();
    }
    g_optimaEscRetryNext = escRetryArmed || netDefer;   // the first attempt leaves its last-resort re-solve to that retry
    g_optimaNetSkipped = false;
    g_netDeferArmed = netDefer && !escRetryArmed && !lsRetryArmed;
    long int status = GEM_run_single( uPrimalSol );
    g_netDeferArmed = false;
    g_optimaEscRetryNext = false;
    if( warmGoesCold && optimaReq && !lsRetryArmed && multi_ptr()->base_param()->OptimaLineSearch > 0.
        && status != OK_GEM_SOP && status != OK_GEM_SHP )
        native_trace_decide( "escretry skipped=warm requested=%ld first=%ld", (long)requested, (long)status );
    auto isOkStatus =[]( long int st ) { return st == OK_GEM_AOP || st == OK_GEM_SOP || st == OK_GEM_HOP || st == OK_GEM_SHP
                                                || st == OK_GEM_AIA || st == OK_GEM_SIA; };
    if( lsBefore )
    {
        const bool okNow = status == OK_GEM_AOP || status == OK_GEM_SOP || status == OK_GEM_HOP || status == OK_GEM_SHP
                        || status == OK_GEM_AIA || status == OK_GEM_SIA;
        if( !okNow && netDefer && !escRetryArmed && !lsRetryArmed && !g_optimaNetSkipped )
            native_trace_decide( "netdefer rerun=0 requested=%ld first=%ld", (long)requested, (long)status );
        if( !okNow && ( escRetryArmed || lsRetryArmed || g_optimaNetSkipped ) )
        {
            if( netDefer && !escRetryArmed && !lsRetryArmed )
                native_trace_decide( "netdefer rerun=1 requested=%ld first=%ld", (long)requested, (long)status );
            DbrCopy failed = CopyNodeData();
            const std::string failedError = ipmlog_error;
            long int itf = pmm->ITF, itg = pmm->ITG; double seconds = CalcTime;
            RestoreNodeData( lsBefore );                  // the first attempt's INPUTS
            if( keepSeed && (long int)seedY.size() == pmm->L )   // and its warm seed
            {
                std::copy( seedY.begin(), seedY.end(), pmm->Y ); std::copy( seedX.begin(), seedX.end(), pmm->X );
                std::copy( seedLnGam.begin(), seedLnGam.end(), pmm->lnGam );
                std::copy( seedXF.begin(), seedXF.end(), pmm->XF ); std::copy( seedYF.begin(), seedYF.end(), pmm->YF );
                std::copy( seedU.begin(), seedU.end(), pmm->U );
            }
            CNode->NodeStatusCH = requested;
            if( lsRetryArmed ) g_optimaLineSearchRetry = true; else g_optimaLSEscapeOff = true;
            const long int second = GEM_run_single( uPrimalSol );
            g_optimaLineSearchRetry = false; g_optimaLSEscapeOff = false;
            itf += pmm->ITF; itg += pmm->ITG; seconds += CalcTime;
            native_trace_decide( "%s requested=%ld first=%ld second=%ld", lsRetryArmed ? "lsretry" : "escretry",
                                 (long)requested, (long)status, (long)second );
            node_logger->log( retryLevel( isOkStatus( second ) ), "GEM_run(): mode {} failed ({}) - re-solved once from the same inputs with {}: {}",
                               (long)requested, (long)status,
                               lsRetryArmed ? "the line-search retry" : "the stall escape off",
                               isOkStatus( second ) ? "recovered" : "still failed" );
            const bool ok2 = second == OK_GEM_AOP || second == OK_GEM_SOP || second == OK_GEM_HOP || second == OK_GEM_SHP
                          || second == OK_GEM_AIA || second == OK_GEM_SIA;
            if( !ok2 ) { RestoreNodeData( failed ); ipmlog_error = failedError; }
            failed.reset();
            pmm->ITF = itf; pmm->ITG = itg; NumIterFIA = itf; NumIterIPM = itg;
            CNode->IterDone = itf + itg; CalcTime = seconds;
            status = CNode->NodeStatusCH;
        }
        lsBefore.reset();
    }
    // pa_IpmLevelStart: a call whose native part started from the leveled solution and did not end OK is solved
    // again once from the ordinary start; if that fails too, the first result is kept.
    if( lvlBefore )
    {
        if( g_ipmLevelUsed && !isOkStatus( status ) )
        {
            DbrCopy failed = CopyNodeData();
            const std::string failedError = ipmlog_error;
            long int itf = pmm->ITF, itg = pmm->ITG; double seconds = CalcTime;
            RestoreNodeData( lvlBefore );
            CNode->NodeStatusCH = requested;
            clearipmLogError();
            g_ipmLevelOff = true;
            const long int second = GEM_run_single( uPrimalSol );
            g_ipmLevelOff = false;
            itf += pmm->ITF; itg += pmm->ITG; seconds += CalcTime;
            // pa_IpmWarmAbsent 2: an OK retry that leaves out a solution phase which should form is not kept
            const long int kMiss = isOkStatus( second ) ? multi_ptr()->SupersaturatedAbsentSolution() : -1;
            const bool ok2 = isOkStatus( second ) && kMiss < 0;
            native_trace_decide( "natlvlretry requested=%ld first=%ld second=%ld missing=%s", (long)requested, (long)status, (long)second,
                                 kMiss < 0 ? "-" : trace_safe_name( char_array_to_string( pmm->SF[kMiss] + MAXSYMB, MAXPHNAME ) ).c_str() );
            if( kMiss >= 0 )
                node_logger->debug( "GEM_run(): the retry from the ordinary start leaves out {} (index {:.3g}); its result is not kept",
                                    trace_safe_name( char_array_to_string( pmm->SF[kMiss] + MAXSYMB, MAXPHNAME ) ), pmm->Falp[kMiss] );
            node_logger->log( retryLevel( ok2 ), "GEM_run(): mode {} failed ({}) after the leveled start - solved again from the ordinary start: {}",
                               (long)requested, (long)status, ok2 ? "recovered" : "still failed" );
            if( !ok2 ) { RestoreNodeData( failed ); ipmlog_error = failedError; }
            failed.reset();
            pmm->ITF = itf; pmm->ITG = itg; NumIterFIA = itf; NumIterIPM = itg;
            CNode->IterDone = itf + itg; CalcTime = seconds;
            status = CNode->NodeStatusCH;
        }
        lvlBefore.reset();
    }
    if( requested == NEED_GEM_AIA && status == ERR_GEM_AIA && !kinetics && multi_ptr()->base_param()->FailRescue <= 0 )
    {
        const long int nudges = multi_ptr()->base_param()->ColdRetryNudges;
        if( nudges > 0 )
            status = GEM_run_cold_retry( nudges );
    }
    // pa_OptimaColdRetry > 0: a warm Optima call (SOP, or SHP whose Optima leg failed) that did
    // not return OK is re-solved cold as AOP from the same inputs. With pa_OptimaCgSeed > 0 a
    // failed cold call is tried once more from the column-generation seed. A retry that is not OK
    // hands the failed call back exactly as it was.
    const bool optimaColdRetry = ( multi_ptr()->base_param()->OptimaColdRetry > 0 );   // pa_OptimaColdRetry
    if( optimaColdRetry && !kinetics && !CalculationCancelled() && ( requested == NEED_GEM_SOP || requested == NEED_GEM_SHP )
        && status != OK_GEM_SOP && status != OK_GEM_SHP && status != OK_GEM_AOP
        && status != OK_GEM_SIA && status != OK_GEM_AIA )
        status = GEM_run_optima_cold_retry( requested );
    // pa_OptimaCgSeed is used only as a second attempt of a failed cold AOP call (see
    // g_optimaCgSeedArmed). A retry that is not OK hands the first failure back unchanged.
    if( multi_ptr()->base_param()->OptimaCgSeed > 0. && !kinetics && requested == NEED_GEM_AOP && status != OK_GEM_AOP )
    {
        DbrCopy failed = CopyNodeData();
        const std::string failedError = ipmlog_error;
        long int itf = pmm->ITF, itg = pmm->ITG; double seconds = CalcTime;
        const long int second = GEM_run_aop_cgseed( itf, itg, seconds );
        if( second != OK_GEM_AOP ) { RestoreNodeData( failed ); ipmlog_error = failedError; }
        failed.reset();
        pmm->ITF = itf; pmm->ITG = itg; NumIterFIA = itf; NumIterIPM = itg;
        CNode->IterDone = itf + itg; CalcTime = seconds;
        status = CNode->NodeStatusCH;
    }
    if( fastAnswer )
    {
        // The full solve can end in another basin than the quick try; the lower energy is returned.
        const bool fullHasG = status == OK_GEM_AOP || status == BAD_GEM_AOP;
        const double gFull = CNode->Gs;
        const bool quickBetter = fullHasG && fastAnswerG < gFull - 1e-9 * std::max( 1., fabs( gFull ) );
        native_trace_decide( "fastkeepbetter quick=%.12e full=%.12e status=%ld kept=%s", fastAnswerG, gFull, (long)status,
                             quickBetter ? "quick" : "full" );
        if( quickBetter )
        {
            RestoreNodeData( fastAnswer );
            CNode->NodeStatusCH = status = OK_GEM_AOP;
            g_aqueousAbsent = fastAqAbsent;
            SyncMultiWithDataBr();   // a later warm start begins from the answer returned
            clearipmLogError();
            node_logger->debug( "GEM_run(): the quick try's answer has a lower Gibbs energy than the full solve's; it is returned" );
        }
        fastAnswer.reset();
    }
    if( fastFailed )
    {
        pmm->ITF += fastF; pmm->ITG += fastG;
        NumIterFIA = pmm->ITF; NumIterIPM = pmm->ITG;
        CNode->IterDone = pmm->ITF + pmm->ITG;
        CalcTime += fastSec;
    }
#ifdef USE_OPTIMA_SOLVER
    if( isOkStatus( status ) )
        multi_ptr()->WarnCollapsedTwins();
#endif
    // The answer has an aqueous phase with no water: pH, pe and ionic strength are reported as 0.
    if( isOkStatus( status ) && g_aqueousAbsent )
    {
        native_trace_decide( "aqgone status=%ld", (long)status );
        static thread_local bool warned = false;
        if( !warned )
            node_logger->warn( "GEM_run(): the aqueous phase has no water left, so pH, pe and ionic strength are reported as 0" );
        warned = true;
    }
    return status;
}

// One GEM_run_single() with the legacy retry: with the line search on, a failed call is re-run
// once from the same inputs with the stall escape, the objective memo and reject_if_worse off
// (g_optimaLSEscapeOff); a retry that is not OK hands the first failure back. Used by the later
// retry steps (the warm->cold leg, the column-generation seed). Accumulates into the caller's
// totals.
long int TNode::GEM_run_single_legacy_retry( bool uPrimalSol, long int& itf, long int& itg, double& seconds, const char* step )
{
    const long int requested = CNode->NodeStatusCH;
    auto isOk = []( long int st ) { return st == OK_GEM_AOP || st == OK_GEM_SOP || st == OK_GEM_HOP || st == OK_GEM_SHP
                                           || st == OK_GEM_AIA || st == OK_GEM_SIA; };
    const bool armed = multi_ptr()->base_param()->OptimaLineSearch > 0. && !g_optimaLSEscapeOff;
    DbrCopy before;
    if( armed )
    {
        before = CopyNodeData();
    }
    long int st = GEM_run_single( uPrimalSol );
    itf += pmm->ITF; itg += pmm->ITG; seconds += CalcTime;
    if( armed && !isOk( st ) )
    {
        DbrCopy failed = CopyNodeData();
        const std::string failedError = ipmlog_error;
        RestoreNodeData( before );
        CNode->NodeStatusCH = requested;
        g_optimaLSEscapeOff = true;
        const long int second = GEM_run_single( uPrimalSol );
        g_optimaLSEscapeOff = false;
        itf += pmm->ITF; itg += pmm->ITG; seconds += CalcTime;
        native_trace_decide( "escretry step=%s requested=%ld first=%ld second=%ld", step, (long)requested, (long)st, (long)second );
        node_logger->log( retryLevel( isOk( second ) ), "GEM_run(): {} attempt failed ({}) - re-solved with the stall escape off: {}",
                           step, (long)st, isOk( second ) ? "recovered" : "still failed" );
        if( !isOk( second ) ) { RestoreNodeData( failed ); ipmlog_error = failedError; }
        failed.reset();
        st = CNode->NodeStatusCH;
    }
    if( before ) before.reset();
    return st;
}

// Cold AOP with the column-generation seed armed (one call); accumulates iterations/time into the caller's totals.
long int TNode::GEM_run_aop_cgseed( long int& itf, long int& itg, double& seconds )
{
    CNode->NodeStatusCH = NEED_GEM_AOP;
    long int st;
    {
        // the seed is armed for this retry only, also when it throws
        auto seedBack = onScopeExit( [armed0 = g_optimaCgSeedArmed]() { g_optimaCgSeedArmed = armed0; } );
        g_optimaCgSeedArmed = true;
        st = GEM_run_single_legacy_retry( false, itf, itg, seconds, "cgseed" );
    }
    native_trace_decide( "cgseedretry aop=%ld", (long)st );
    node_logger->log( retryLevel( st == OK_GEM_AOP ), "GEM_run(): cold AOP failed - retried from the column-generation seed: {}",
                       st == OK_GEM_AOP ? "recovered" : "still failed" );
    return st;
}

// Cold AOP re-solve of a failed warm Optima call (pa_OptimaColdRetry). The inputs (bIC, T, P,
// dll/dul) are still in CNode, since packDataBr() writes only outputs. An OK_GEM_AOP result is
// reported under the cold code (as SIA's switch to OK_GEM_AIA); anything else restores the
// failed call's DATABR, status and error message.
long int TNode::GEM_run_optima_cold_retry( long int requested )
{
    DbrCopy failed = CopyNodeData();
    const std::string failedError = ipmlog_error;
    const long int failedStatus = failed->NodeStatusCH;
    long int itf = pmm->ITF, itg = pmm->ITG;
    double seconds = CalcTime;

    CNode->NodeStatusCH = NEED_GEM_AOP;
    long int cold = GEM_run_single_legacy_retry( false, itf, itg, seconds, "coldleg" );
    if( cold != OK_GEM_AOP && multi_ptr()->base_param()->OptimaCgSeed > 0. )   // the column-generation seed as a second attempt here too
        cold = GEM_run_aop_cgseed( itf, itg, seconds );
    native_trace_decide( "optimacoldretry requested=%ld failed=%ld aop=%ld", (long)requested,
                         (long)failedStatus, (long)cold );
    node_logger->log( retryLevel( cold == OK_GEM_AOP ), "GEM_run(): warm Optima call (mode {}) failed ({}) - re-solved cold as AOP: {}",
                       (long)requested, (long)failedStatus, cold == OK_GEM_AOP ? "recovered" : "still failed" );
    if( cold != OK_GEM_AOP )
    {
        RestoreNodeData( failed );
        ipmlog_error = failedError;
    }
    failed.reset();
    pmm->ITF = itf;
    pmm->ITG = itg;
    NumIterFIA = itf;
    NumIterIPM = itg;
    CNode->IterDone = itf + itg;
    CalcTime = seconds;
    return CNode->NodeStatusCH;
}

// Whether the amounts of a saved answer balance the bulk composition b (one value per IC of the DATABR) under the
// per-element test of the solve itself (relative to DHBM, or also absolute with pa_DT); the charge row is left out.
// False when not every species or element is in the DATABR: the balance cannot be computed, so the answer is not kept.
bool TNode::NudgedAnswerBalances( const DATABR* d, const std::vector<double>& b, double& worstRel ) const
{
    worstRel = 0.;
    if( CSD->nDCb != CSD->nDC || CSD->nICb != CSD->nIC || (long int)b.size() < CSD->nICb )
        return false;
    const double dtExp = fabs( (double)multi_ptr()->base_param()->DT );
    const double absCut = ( dtExp < 2. ) ? pmm->DHBM : pow( 10., -dtExp );
    // pa_MbClassRule > 0: as the solver's own test, a trace element keeps the relative test, a major one only an absolute cutoff
    const double classRule = multi_ptr()->base_param()->MbClassRule;
    double traceB = 0.;
    if( classRule > 0. )
    {
        for( long int i = 0; i < CSD->nICb; i++ )
            if( CSD->ccIC[ CSD->xic[i] ] != IC_CHARGE ) traceB = std::max( traceB, b[(size_t)i] );
        traceB *= classRule;
    }
    const double absCls = ( dtExp >= 2. ) ? pow( 10., -dtExp ) : pmm->DHBM * 1e5;
    // The solver applies the absolute cutoffs to the rescaled system (pa_DG): its scale factor is pa_DG over the sum of the
    // element amounts (SystemTotalMolesIC()), so a residual here is multiplied by the same factor before those comparisons.
    double scale = 1.;
    if( multi_ptr()->base_param()->DG > 1e-5 )
    {
        double sumB = 0.;
        for( long int i = 0; i < CSD->nICb; i++ )
            if( CSD->ccIC[ CSD->xic[i] ] != IC_CHARGE ) sumB += b[(size_t)i];
        if( sumB > 0. ) scale = multi_ptr()->base_param()->DG / sumB;
    }
    bool ok = true;
    for( long int i = 0; i < CSD->nICb; i++ )
    {
        const long int ic = CSD->xic[i];
        if( CSD->ccIC[ic] == IC_CHARGE )
            continue;
        double c = b[(size_t)i];
        for( long int jj = 0; jj < CSD->nDCb; jj++ )
            c -= CSD->A[ CSD->xdc[jj] * CSD->nIC + ic ] * d->xDC[jj];
        const double a = fabs( c ), bar = b[(size_t)i] * pmm->DHBM;
        const double r = bar > 0. ? a / bar : ( a > 0. ? 1e300 : 0. );
        worstRel = std::max( worstRel, r );
        const double aScaled = a * scale;   // the residual in the solver's units, for the absolute cutoffs
        if( classRule > 0. )
        {
            if( b[(size_t)i] < traceB ? ( r > 1. ) : ( aScaled > absCls ) )
                ok = false;
        }
        else if( !multi_ptr()->base_param()->DT ? ( r > 1. ) : ( r > 1. && aScaled > absCut ) )
            ok = false;
    }
    return ok;
}

// Recovery of a failed cold native call (pa_ColdRetryNudges): a converged solve one 1e-15 nudge
// away is a warm start from which SIA reaches the equilibrium at the exact composition. Every
// nudge is undone before the warm solve. If that warm solve fails, the nudged answer is returned
// instead. A call that no nudge recovers is handed back exactly as it failed.
long int TNode::GEM_run_cold_retry( long int maxNudges )
{
    const long int nIC = CSD->nICb;
    DbrCopy failed = CopyNodeData();
    const std::string failedError = ipmlog_error;
    const std::vector<double> b0( CNode->bIC, CNode->bIC + nIC );
    long int itf = pmm->ITF, itg = pmm->ITG;
    double seconds = CalcTime;

    native_trace_quiet( true );
    bool quietOn = true;   // trace output comes back also when a retry throws
    auto quietBack = onScopeExit( [&]() { if( quietOn ) native_trace_quiet( false ); } );
    long int result = ERR_GEM_AIA;
    // The first nudged cold answer, kept in case the warm re-solve at the exact composition fails.
    DbrCopy nudgedOk;
    double nudgedK = 0.;
    bool nudgedBal = false;
    for( long int n = 0; n < maxNudges && result == ERR_GEM_AIA; n++ )
    {
        const double k = ( n % 2 == 0 ? 1. : -1. ) * (double)( n / 2 + 1 );
        for( long int i = 0; i < nIC; i++ )
            CNode->bIC[i] = b0[(size_t)i] * ( 1. + ( ( i % 2 ) ? -1. : 1. ) * k * 1e-15 );
        CNode->NodeStatusCH = NEED_GEM_AIA;
        const long int cold = GEM_run_single( false );
        itf += pmm->ITF; itg += pmm->ITG; seconds += CalcTime;
        long int warm = -1;
        if( cold == OK_GEM_AIA )
        {
            // the first nudged answer is kept; a later one replaces it only if it balances and the kept one does not
            double relNow = 0.;
            const bool balNow = NudgedAnswerBalances( CNode, b0, relNow );
            if( !nudgedOk || ( balNow && !nudgedBal ) )
            {
                if( !nudgedOk )
                {
                    nudgedOk = NewNodeData();
                }
                { DATABR* live = CNode; CNode = nudgedOk.get(); databr_copy( live ); CNode = live; nudgedOk.parked = floorParkedAmount; }
                nudgedK = k;
                nudgedBal = balNow;
            }
            for( long int i = 0; i < nIC; i++ )
                CNode->bIC[i] = b0[(size_t)i];
            CNode->NodeStatusCH = NEED_GEM_SIA;
            warm = GEM_run_single( false );
            itf += pmm->ITF; itg += pmm->ITG; seconds += CalcTime;
            if( warm == OK_GEM_SIA || warm == OK_GEM_AIA )
                result = OK_GEM_AIA;
            else if( warm == BAD_GEM_SIA || warm == BAD_GEM_AIA )
                result = BAD_GEM_AIA;
            else if( nudgedOk )
            {   // the nudged answer is off the exact composition by only |k|*1e-15 of each amount
                double worstRel = 0.;
                if( NudgedAnswerBalances( nudgedOk.get(), b0, worstRel ) )
                {
                    RestoreNodeData( nudgedOk );
                    for( long int i = 0; i < nIC; i++ )
                        CNode->bIC[i] = b0[(size_t)i];
                    result = OK_GEM_AIA;
                    native_trace_decide( "coldretry-keepnudged nudge=%+g mb_rel=%.3e", nudgedK, worstRel );
                    node_logger->info( "GEM_run(): the warm check at the exact composition failed; kept the answer "
                                       "solved at a composition nudged by {:g}e-15 of each amount", nudgedK );
                }
                else
                {
                    native_trace_decide( "coldretry-keepnudged-refused nudge=%+g mb_rel=%.3e", nudgedK, worstRel );
                    node_logger->info( "GEM_run(): the answer solved at a nudged composition does not balance the exact "
                                       "composition, so it is not kept" );
                }
            }
        }
        native_trace_decide( "coldretry attempt=%ld nudge=%+g aia=%ld sia=%ld itf=%ld itg=%ld",
                             (long)( n + 1 ), k, (long)cold, (long)warm, (long)itf, (long)itg );
    }
    native_trace_quiet( false );
    quietOn = false;
    if( nudgedOk )
        nudgedOk.reset();
    node_logger->log( retryLevel( result != ERR_GEM_AIA ), "GEM_run(): cold native call failed - retried from nudged compositions (up to {}): {}",
                       (long)maxNudges, result == ERR_GEM_AIA ? "still failed" : "recovered" );

    if( result == ERR_GEM_AIA )
    {
        RestoreNodeData( failed );            // the failed call as it was, status ERR_GEM_AIA
        ipmlog_error = failedError;
    }
    else
    {
        CNode->NodeStatusCH = result;
        native_trace_run_result( *pmm, NEED_GEM_AIA, result, multi_base );
    }
    failed.reset();
    pmm->ITF = itf;
    pmm->ITG = itg;
    NumIterFIA = itf;
    NumIterIPM = itg;
    CNode->IterDone = itf + itg;
    CalcTime = seconds;
    return CNode->NodeStatusCH;
}

long int TNode::GEM_run_single( bool uPrimalSol )
{
    CalcTime = 0.0;
    PrecLoops = 0; NumIterFIA = 0; NumIterIPM = 0;
    clearipmLogError();

    try
    {
        ipmlog_file->debug(" GEM_run() begin Mode= {}", CNode->NodeStatusCH);

#ifndef NDEBUG
        // Bulk composition as received, before any internal processing (debug level).
        if (node_logger->should_log(spdlog::level::debug)) {
            for (long int i = 0; i < CSD->nICb; i++)
                node_logger->debug("bIC[{}] {} = {:.6e}", i, CSD->ICNL[CSD->xic[i]], CNode->bIC[i]);
        }
        // Warn about an IC at or below the numerical floor.
        for (long int i = 0; i < CSD->nICb; i++) {
            if (CNode->bIC[i] > 0. && CNode->bIC[i] <= pmm->DcMinM)
                node_logger->warn("bIC[{}] {} = {:.6e} is at/below the numerical floor (DcMinM={:.3e})",
                                   i, CSD->ICNL[CSD->xic[i]], CNode->bIC[i], pmm->DcMinM);
        }
#endif

        // Checking T and P  for interpolation intervals
        check_TP( CNode->TK, CNode->P);
        // Unpacking work DATABR structure into MULTI (GEM IPM structure): uses DATACH
        // setting up up PIA or AIA mode
        if( CNode->NodeStatusCH == NEED_GEM_SIA || CNode->NodeStatusCH == NEED_GEM_SOP )
        {
            pmm->pNP = 1;
            // a kinetic step reads the node's own amounts, as in a cold call: the solver may hold another node's
            if( CNode->dt > 0. )
                uPrimalSol = true;
            unpackDataBr( uPrimalSol );
        }
        else if( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_AOP
                 || CNode->NodeStatusCH == NEED_GEM_ROP || CNode->NodeStatusCH == NEED_GEM_HOP
                 || CNode->NodeStatusCH == NEED_GEM_SHP )
        {
            pmm->pNP = 0; // As default setting AIA/AOP/ROP/HOP/SHP mode - ROP is a single mode
                          // (no warm pair), HOP's first leg is the cold native solve, and
                          // SHP's warm native leg sets pmm->pNP = 1 itself inside
                          // CalculateEquilibriumStateHOP().
            if (CNode->dt > 0.)
                uPrimalSol = true;
            unpackDataBr( uPrimalSol );
        }
        else
            return CNode->NodeStatusCH;

        // Complete run configuration into the trace, once per call and for every mode: after
        // unpackDataBr() (pmm->B[] holds the caller's bulk vector) and before the dispatch
        // (NodeStatusCH is still the request). No-op unless GEMS3K_NATIVE_TRACE_FILE is set.
        native_trace_run_header( *pmm, multi_ptr()->base_param(), CNode->NodeStatusCH );
        // The mode as requested, kept for the result record below (the dispatch and
        // packDataBr() overwrite NodeStatusCH with the outcome).
        const long int traceRequestedMode = CNode->NodeStatusCH;

        // added 18.12.14 DK : setting chemical kinetics time counter and variables
        node_logger->debug("GEM_run dTime:{}, TimeStep: {} Time: {}", CNode->dt, CNode->NodeStatusFMT, CNode->Tm);
        if( CNode->dt <= 0. )
        {  // no kinetics to consider
            pmm->kTau = 0.;
            pmm->kdT = 0.;
            pmm->ITau = -1;
            pmm->pKMM = 2;  // no need to allocate TKinMet instances
        }
        else {   // considering kinetics
            pmm->kTau = CNode->Tm;
            pmm->kdT = CNode->dt;
            if( pmm->ITau < 0 && CNode->Tm/CNode->dt < 1e-9 )
            {   // we need to initialize TKinMet
                pmm->pKMM = -1;
                pmm->ITau = -1;
                kinOwnerHandle = CNode->NodeHandle;
            }
            else  // TKinMet exists, simulation continues
            {
                pmm->pKMM = 1; // pmm->ITau = CNode->Tm/CNode->dt;
                // The rate laws keep the starting amounts and surface areas of the node that started them.
                if( CNode->NodeHandle != kinOwnerHandle )
                {
                    native_trace_decide( "kinowner node=%ld owner=%ld", (long)CNode->NodeHandle, (long)kinOwnerHandle );
                    if( !kinOwnerWarned )
                        node_logger->warn( "GEM_run(): node {} takes a kinetic step with the rate-law history (starting amounts, "
                                           "surface areas) of node {}. Use one TNode for each node with kinetics.",
                                           CNode->NodeHandle, kinOwnerHandle );
                    kinOwnerWarned = true;
                }
            }
        }

        // Invalidate the previous call's per-leg split before the dispatch, so only a mode that
        // actually ran two legs reports one.
        multi_ptr()->hop_split = TMultiBase::HopLegSplit();

        // Optima modes dispatch to ipm_optima.cpp. Without USE_OPTIMA_SOLVER they fall back to the
        // equivalent native AIA/SIA solve rather than failing.
        if( CNode->NodeStatusCH == NEED_GEM_HOP || CNode->NodeStatusCH == NEED_GEM_SHP )
        {
#ifdef USE_OPTIMA_SOLVER
            // Hybrid: native selects the phases, then a warm Optima leg finishes (restoring
            // native's answer as BAD_GEM_HOP if it fails) - TMultiBase::CalculateEquilibriumStateHOP().
            // SHP is HOP with a warm native leg (with a cold fallback inside).
            // A native leg stopped by pa_IpmNoProgress hands its last state to the Optima leg.
            // Also with a pH or Eh target (pa_HopNoProgTargets): the native leg does not use it, the Optima leg does.
            NoProgArm arm( CNode->dt <= 0. && ( multi_ptr()->base_param()->HopNoProgTargets > 0
                                              || multi_ptr()->GetControlConditions().empty() ) );
            CalcTime = multi_ptr()->CalculateEquilibriumStateHOP( NumIterFIA, NumIterIPM,
                                       CNode->NodeStatusCH == NEED_GEM_SHP );
            // The same checks for a lower valley as after an AOP/SOP call; each keeps only a lower G.
            CalcTime += multi_ptr()->OptimaCopySwap( NumIterFIA, NumIterIPM );   // pa_OptimaCopySwap
            CalcTime += multi_ptr()->OptimaTpdReseed( NumIterFIA, NumIterIPM );   // pa_OptimaTpdReseed
#else
            node_logger->warn("GEM_run(): NEED_GEM_HOP/SHP requested but GEMS3K was not built with "
                               "USE_OPTIMA_SOLVER - falling back to the equivalent native {} solve",
                               CNode->NodeStatusCH == NEED_GEM_SHP ? "SIA" : "AIA");
            CNode->NodeStatusCH = ( CNode->NodeStatusCH == NEED_GEM_SHP ) ? NEED_GEM_SIA : NEED_GEM_AIA;
            pmm->pNP = ( CNode->NodeStatusCH == NEED_GEM_SIA ) ? 1 : 0;
            CalcTime = multi_ptr()->CalculateEquilibriumState( NumIterFIA, NumIterIPM );
#endif
        }
        else if( CNode->NodeStatusCH == NEED_GEM_AOP || CNode->NodeStatusCH == NEED_GEM_SOP
            || CNode->NodeStatusCH == NEED_GEM_ROP )
        {
#ifdef USE_OPTIMA_SOLVER
            CalcTime = multi_ptr()->CalculateEquilibriumStateOptima( NumIterFIA, NumIterIPM,
                                       CNode->NodeStatusCH == NEED_GEM_ROP );
            if( CNode->NodeStatusCH != NEED_GEM_ROP )
                CalcTime += multi_ptr()->OptimaCopySwap( NumIterFIA, NumIterIPM );   // pa_OptimaCopySwap
            if( CNode->NodeStatusCH != NEED_GEM_ROP )
                CalcTime += multi_ptr()->OptimaTpdReseed( NumIterFIA, NumIterIPM );   // pa_OptimaTpdReseed
#else
            node_logger->warn("GEM_run(): NEED_GEM_AOP/SOP/ROP requested but GEMS3K was not built with "
                               "USE_OPTIMA_SOLVER - falling back to the equivalent native {} solve",
                               CNode->NodeStatusCH == NEED_GEM_SOP ? "SIA" : "AIA");
            CNode->NodeStatusCH = ( CNode->NodeStatusCH == NEED_GEM_SOP ) ? NEED_GEM_SIA : NEED_GEM_AIA;
            CalcTime = multi_ptr()->CalculateEquilibriumState( NumIterFIA, NumIterIPM );
#endif
        }
        else
        {
#ifdef USE_OPTIMA_SOLVER
            NoProgArm arm( CNode->dt <= 0. && multi_ptr()->GetControlConditions().empty()
                           && multi_ptr()->base_param()->NativeOptimaFinish > 0 );
            bool tpChangedHere = false, warmHere = false;   // this call: new T or P, warm start (pa_IpmWarmAbsent 2)
            try
            {
                // an error here may be recovered below: it is logged there only if it is not
                tpChangedHere = pmm->pTPD < 2; warmHere = pmm->pNP != 0;   // read after a rescue (pa_IpmWarmAbsent 2)
                struct HandledErrors { HandledErrors() { g_errorsHandledByCaller++; } ~HandledErrors() { g_errorsHandledByCaller--; } } handled;
                // pa_NoWaterLogO2: no aqueous phase and nothing fixes the redox level: the Optima path with the O2 target
                double nwSec = 0.;
                if( CNode->dt <= 0. && ( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_SIA )
                    && multi_ptr()->NoWaterNativeHandOff( NumIterFIA, NumIterIPM, nwSec ) )
                    CalcTime = nwSec + multi_ptr()->OptimaTpdReseed( NumIterFIA, NumIterIPM );   // pa_OptimaTpdReseed
                else
                CalcTime = multi_ptr()->CalculateEquilibriumState( /*RefineLoops,*/ NumIterFIA, NumIterIPM  );
            }
            catch( TError& nerr )
            {
                // Native stopped at its iteration limit, or its linear system broke down: let Optima find the
                // answer; otherwise report the failure.
                double optSec = 0.;
                const bool limit = nerr.title.rfind( "E06IPM", 0 ) == 0;
                const bool broken = nerr.title.rfind( "E07IPM", 0 ) == 0;
                if( !( ( limit || broken ) && CNode->dt <= 0.
                       && ( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_SIA )
                       && multi_ptr()->NativeOptimaRescue( NumIterFIA, NumIterIPM, optSec, broken ) ) )
                {
                    // pa_IpmNoProgress stopped native and the finish failed: solve again cold without the stop.
                    if( !( limit && g_ipmNoProgFired ) )
                    {
                        LogError( nerr.title, nerr.mess );
                        throw;
                    }
                    g_ipmNoProgArmed = false;
                    pmm->pNP = 0;
                    const long int fia0 = NumIterFIA, ipm0 = NumIterIPM;
                    try
                    {
                        CalcTime = multi_ptr()->CalculateEquilibriumState( NumIterFIA, NumIterIPM );
                        NumIterFIA += fia0; NumIterIPM += ipm0;
                        native_trace_decide( "ipmnoprog-retry ok=1" );
                    }
                    catch( TError& )
                    {
                        native_trace_decide( "ipmnoprog-retry ok=0" );
                        LogError( nerr.title, nerr.mess );
                        throw nerr;
                    }
                }
                else
                {
                    CalcTime = multi_ptr()->GetPM()->t_elap_sec + optSec;
                    // pa_IpmWarmAbsent 2: a warm call after a change of T or P that ended through the rescue gets the same
                    // check of absent phases as the normal warm path; a phase that lowers G sends the call to a cold solve
                    extern thread_local bool g_tpChangedCall;
                    g_tpChangedCall = tpChangedHere;   // the rescue's own start reset it
                    if( warmHere && tpChangedHere && multi_ptr()->base_param()->IpmWarmAbsent >= 2
                        && multi_ptr()->WarmAbsentSolutionCheck( [&]() { double t = 0.; for( long int kk = 0; kk < pmm->FI; kk++ ) t += pmm->XF[kk];
                                                                         return 1e-9 * t; }() ) >= 0 )   // an Optima answer keeps absent phases at a floor amount
                    {
                        native_trace_decide( "warmabsent-after-rescue cold=1" );
                        pmm->pNP = 0;
                        const long int fia0 = NumIterFIA, ipm0 = NumIterIPM;
                        try
                        {
                            CalcTime += multi_ptr()->CalculateEquilibriumState( NumIterFIA, NumIterIPM );
                            NumIterFIA += fia0; NumIterIPM += ipm0;
                        }
                        catch( TError& ) { native_trace_decide( "warmabsent-after-rescue ok=0" ); throw; }
                    }
                }
            }
#else
            CalcTime = multi_ptr()->CalculateEquilibriumState( /*RefineLoops,*/ NumIterFIA, NumIterIPM  );
#endif
            // The finishing steps of a native answer
            auto finish = [&]() {
                // pa_TracePolish: solve each trace element again with the other potentials fixed.
                if( ( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_SIA ) && CNode->dt <= 0.
                    && multi_ptr()->base_param()->TracePolish > 0. )
                    multi_ptr()->TracePolish( multi_ptr()->base_param()->TracePolish );
                // A dissolved species whose activity does not match its molality: the same finish (or a warning).
                if( ( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_SIA ) && CNode->dt <= 0. )
                    multi_ptr()->ActivityConsistencyCheck();
#ifdef USE_OPTIMA_SOLVER
                // A trace solid phase that still tends to grow: let Optima finish, keep only a better answer.
                if( ( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_SIA ) && CNode->dt <= 0. )
                    CalcTime += multi_ptr()->NativeOptimaFinish( NumIterFIA, NumIterIPM );
#endif
            };
            finish();
#ifdef USE_OPTIMA_SOLVER
            // The finish for a growing trace solid found no lower energy: the phase can sit on the wrong side of its own miscibility
            // gap. It is put in once at the composition where it lowers G; the lower G is kept.
            if( multi_ptr()->trace_growth_refused && multi_ptr()->base_param()->IpmColdAbsent > 0 && CNode->dt <= 0.
                && ( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_SIA ) )
            {
                const double g0 = pmm->FX;
                native_trace_decide( "tracegrowth-reseed" );
                CalcTime += multi_ptr()->OptimaTpdReseed( NumIterFIA, NumIterIPM, false, 1e-4 );
                if( pmm->FX != g0 )
                    finish();
            }
            // pa_IpmColdAbsent: a cold answer can leave out a solid solution that was judged at a poor trace composition;
            // if it is supersaturated at its own best composition, Optima tries it once and the lower G is kept.
            // The check reads the finished answer, so the output reuses its indexes; a new answer is finished again.
            if( multi_ptr()->base_param()->IpmColdAbsent > 0 && CNode->dt <= 0.
                && ( ( CNode->NodeStatusCH == NEED_GEM_AIA && !warmHere )
                     || ( CNode->NodeStatusCH == NEED_GEM_SIA && pmm->pNP == 0 ) ) )   // or a warm call that ended with a cold start
            {
                multi_ptr()->ReportAbsentPhaseIndexes();
                const long int kMiss = multi_ptr()->SupersaturatedAbsentSolution( false, 1e-4 );
                if( kMiss >= 0 )
                {
                    const std::string nm = trace_safe_name( char_array_to_string( pmm->SF[kMiss] + MAXSYMB, MAXPHNAME ) );
                    native_trace_decide( "coldabsent phase=%s index=%.6g", nm.c_str(), pmm->Falp[kMiss] );
                    node_logger->debug( "GEM_run(): the cold answer leaves out {} (index {:.3g}); Optima tries it", nm, pmm->Falp[kMiss] );
                    const double g0 = pmm->FX;
                    CalcTime += multi_ptr()->OptimaTpdReseed( NumIterFIA, NumIterIPM, false );
                    if( pmm->FX != g0 )
                        finish();
                }
            }
#endif
            // pa_AqActivityPrimal: when the activities of dissolved species still disagree with their molality times
            // activity coefficient, the activities and the pH are taken from the amounts of the answer
            {
                MULTI& pm = *multi_ptr()->GetPM();
                if( multi_ptr()->base_param()->AqActivityPrimal > 0 && !pm.MK && !pm.PZ && pm.FIs > 0 && pm.PHC[0] == PH_AQUEL && pm.Y_la && pm.Y_m && pm.Gamma )
                {
                    long int nOff = 0; double worst = 0.;
                    for( long int j = 0; j < pm.L1[0]; j++ )
                    {
                        if( pm.DCC[j] == DC_AQ_SOLVENT || pm.DCC[j] == DC_AQ_SOLVCOM || pm.DCC[j] == DC_AQ_ELECTRON || !( pm.Y_m[j] > 1e-20 ) || !( pm.Gamma[j] > 0. ) ) continue;
                        const double d = std::fabs( pm.Y_la[j] - std::log10( pm.Y_m[j] * pm.Gamma[j] ) );
                        if( d > 0.01 ) { nOff++; worst = std::max( worst, d ); }
                    }
                    if( nOff )
                    {
                        const double pH0 = pm.pH;
                        for( long int j = 0; j < pm.L1[0]; j++ )
                        {
                            if( pm.DCC[j] == DC_AQ_SOLVENT || pm.DCC[j] == DC_AQ_SOLVCOM || pm.DCC[j] == DC_AQ_ELECTRON || !( pm.Y_m[j] > 0. ) || !( pm.Gamma[j] > 0. ) ) continue;
                            pm.Y_la[j] = std::log10( pm.Y_m[j] * pm.Gamma[j] );
                            if( pm.DCC[j] == DC_AQ_PROTON ) pm.pH = -pm.Y_la[j];
                        }
                        native_trace_decide( "aqactivityprimal species=%ld worst=%.3e pH=%.6f pH_dual=%.6f", nOff, worst, pm.pH, pH0 );
                        TNode::node_logger->debug( "Activities of {} dissolved species taken from their amounts (pH {:.6f}, from the potentials {:.6f})",
                                                   nOff, pm.pH, pH0 );
                    }
                }
            }
            // pa_IpmTwinLabel: name the copies of one solid solution by their major end-members
            if( ( CNode->NodeStatusCH == NEED_GEM_AIA || CNode->NodeStatusCH == NEED_GEM_SIA )
                && !multi_ptr()->GetPM()->MK && !multi_ptr()->GetPM()->PZ )
                multi_ptr()->OptimaTwinLabel( true );
        }

        // Two solid solutions that are copies of one another: warn once for the loaded system
        multi_ptr()->CopyDefinitionWarning();
        // Extracting and packing GEM IPM results into work DATABR structure
        packDataBr();
        CNode->IterDone = NumIterFIA+NumIterIPM;
        // GEM_CalcTime() reports the whole call, also when a later leg (an Optima finish) wrote its own counts
        pmm->ITF = NumIterFIA; pmm->ITG = NumIterIPM;
        //**************************************************************
        // only for testing output results for files
        //    GEM_write_dbr( "calculated_dbr.dat",  2 /*json*/ );
        //    GEM_print_ipm( "calc_multi.ipm" );
        // *********************************************************

        // test error result GEM IPM calculation of equilibrium state in MULTI
        long int erCode =  multi_ptr()->testMulti();
        // a cancelled call ends as a failure (verror.h), also when an optional trial after the solve put back an OK answer
        if( !erCode && CalculationCancelled() )
        {
            multi_ptr()->setErrorMessage( 1, "E91IPM", "The calculation was cancelled." );
            erCode = 1;
        }

        if( erCode )
        {
            if( CNode->NodeStatusCH  == NEED_GEM_AIA )
                CNode->NodeStatusCH = BAD_GEM_AIA;
            else if( CNode->NodeStatusCH == NEED_GEM_AOP )
                CNode->NodeStatusCH = BAD_GEM_AOP;
            else if( CNode->NodeStatusCH == NEED_GEM_SOP )
                CNode->NodeStatusCH = BAD_GEM_SOP;
            else if( CNode->NodeStatusCH == NEED_GEM_ROP )
                CNode->NodeStatusCH = BAD_GEM_ROP;
            else if( CNode->NodeStatusCH == NEED_GEM_HOP )
                CNode->NodeStatusCH = BAD_GEM_HOP;
            else if( CNode->NodeStatusCH == NEED_GEM_SHP )
                CNode->NodeStatusCH = BAD_GEM_SHP;
            else
                CNode->NodeStatusCH = BAD_GEM_SIA;

            // internal multi error
            ipmlog_error = pmm->errorCode+ std::string(": ") +  pmm->errorBuf;
            // A thrown error was already logged by Error(); this status path throws nothing.
            // A failed quick try is followed by the full solve, so it is logged at debug, as in Error().
            if( g_errorsHandledByCaller > 0 )
                node_logger->debug( "{}", ipmlog_error );
            else
                node_logger->error( "{}", ipmlog_error );
        }
        else
        {
            if( CNode->NodeStatusCH  == NEED_GEM_AIA )
                CNode->NodeStatusCH = OK_GEM_AIA;
            else if( CNode->NodeStatusCH == NEED_GEM_AOP )
                CNode->NodeStatusCH = OK_GEM_AOP;
            else if( CNode->NodeStatusCH == NEED_GEM_SOP )
                CNode->NodeStatusCH = OK_GEM_SOP;
            else if( CNode->NodeStatusCH == NEED_GEM_ROP )
                CNode->NodeStatusCH = OK_GEM_ROP;
            else if( CNode->NodeStatusCH == NEED_GEM_HOP )
                CNode->NodeStatusCH = OK_GEM_HOP;
            else if( CNode->NodeStatusCH == NEED_GEM_SHP )
                CNode->NodeStatusCH = OK_GEM_SHP;
            else
                CNode->NodeStatusCH = OK_GEM_SIA;
        }

        // The regime this call reached, into the trace (after the status has settled). Not
        // emitted from the catch blocks: a thrown call's reported values are stale. No-op unless
        // GEMS3K_NATIVE_TRACE_FILE is set.
        native_trace_run_result( *pmm, traceRequestedMode, CNode->NodeStatusCH, multi_base );

        return CNode->NodeStatusCH;
    }
    catch(TError& err)
    {
        ipmlog_error = err.title + std::string(": ") + err.mess;
        if( CNode->NodeStatusCH  == NEED_GEM_AIA )
            CNode->NodeStatusCH = ERR_GEM_AIA;
        else if( CNode->NodeStatusCH == NEED_GEM_AOP )
            CNode->NodeStatusCH = ERR_GEM_AOP;
        else if( CNode->NodeStatusCH == NEED_GEM_SOP )
            CNode->NodeStatusCH = ERR_GEM_SOP;
        else if( CNode->NodeStatusCH == NEED_GEM_ROP )
            CNode->NodeStatusCH = ERR_GEM_ROP;
        else if( CNode->NodeStatusCH == NEED_GEM_HOP )
            CNode->NodeStatusCH = ERR_GEM_HOP;
        else if( CNode->NodeStatusCH == NEED_GEM_SHP )
            CNode->NodeStatusCH = ERR_GEM_SHP;
        else
            CNode->NodeStatusCH = ERR_GEM_SIA;
    }
    catch(std::exception& e)
    {
        ipmlog_error = std::string("std::exception: ") + e.what();
        CNode->NodeStatusCH = T_ERROR_GEM;
    }
    catch(...)
    {
        ipmlog_error = "unknown exception";
        CNode->NodeStatusCH = T_ERROR_GEM;
    }
    // an attempt that a retry may recover is logged at debug, as in Error()
    const auto lvl = g_errorsHandledByCaller > 0 ? spdlog::level::debug : spdlog::level::err;
    ipmlog_file->log( lvl, "Error Node:{}  time:{}  dt:{}", CNode->NodeHandle, CNode->Tm, CNode->dt );
    if( multi_ptr()->base_param()->PSM >= 2  )
        ipmlog_file->log( lvl, "{}", ipmlog_error );

    return CNode->NodeStatusCH;
}

// Returns GEMIPM2 calculation time in seconds elapsed during the last call of GEM_run() -
// can be used for monitoring the performance of calculations.
// Return value:  double number, may contain 0.0 if the calculation time is less than the
//                internal time resolution of C/C++ function
double TNode::GEM_CalcTime( long int& NumK2, long int& NumIterFIA1, long int& NumIterIPM1)
{
    NumK2 = pmm->K2;
    NumIterFIA1 = pmm->ITF;
    NumIterIPM1 = pmm->ITG;
    return CalcTime;
}

// To obtain the number of GEM IPM2 iterations performed during the last call of GEM_run() e.g. for monitoring the
// performance of GEMS3K in AIA or SIA modes, or for problem diagnostics.
// Parameters:  long int variables per reference (must be allocated before calling GEM_Iterations(), previous values will be lost. See Return values.
// Return values:
//   Function         Total number of EFD + IPM iterations from the last call to GEM_run()
//   PrecLoops        Number of performed IPM-2 precision refinement loops
//   NumIterFIA       Total number of performed MBR() iterations to obtain a feasible initial approximation for the IPM algorithm.
//   NumIterIPM       Total number of performed IPM main descent algorithm iterations.
long int TNode::GEM_Iterations( long int& PrecLoops_, long int& NumIterFIA_, long int& NumIterIPM_ )
{
    PrecLoops_ = PrecLoops;
    NumIterFIA_ = NumIterFIA;
    NumIterIPM_ = NumIterIPM;
    return NumIterFIA+NumIterIPM;
}

// The last two-leg (HOP/SHP) call's cost, native leg and Optima leg apart - see the
// declaration in node.h and TMultiBase::HopLegSplit.
bool TNode::GEM_IterationsHOP( long int& NumIterFIANative, long int& NumIterIPMNative,
                               long int& NumIterFIAOptima, long int& NumIterIPMOptima,
                               double& TimeNative, double& TimeOptima,
                               bool* Failed ) const
{
    const TMultiBase::HopLegSplit& s = multi_ptr()->hop_split;
    if( !s.valid )
        return false;               // the last solve was not two-leg - leave the outputs alone
    NumIterFIANative = s.fiaNative;
    NumIterIPMNative = s.ipmNative;
    NumIterFIAOptima = s.fiaOptima;
    NumIterIPMOptima = s.ipmOptima;
    TimeNative = s.timeNative;
    TimeOptima = s.timeOptima;
    if( Failed ) *Failed = s.failed;
    return true;
}

// Extracting and packing GEM IPM results into work DATABR structure
void TNode::packDataBr()
{
    long int ii;

    // set default data to DataBr
    //   CNode->NodeStatusCH = NEED_GEM_AIA;
    // pmm->pNP (0 = cold, 1 = warm) selects AIA/SIA vs. AOP/SOP; which pair is read from the
    // still unmodified NodeStatusCH.
    if( CNode->NodeStatusCH == NEED_GEM_ROP || CNode->NodeStatusCH == NEED_GEM_HOP
        || CNode->NodeStatusCH == NEED_GEM_SHP )
    {
        ; // ROP is a single mode, and HOP/SHP are told apart by the caller, not by pmm->pNP
          // (both legs set it themselves). They must be listed here, or the generic branch
          // below would rewrite the node to NEED_GEM_SIA.
    }
    else if( CNode->NodeStatusCH == NEED_GEM_AOP || CNode->NodeStatusCH == NEED_GEM_SOP )
    {
        if( pmm->pNP == 0 )
            CNode->NodeStatusCH = NEED_GEM_AOP;
        else
            CNode->NodeStatusCH = NEED_GEM_SOP;
    }
    else
    {
        if( pmm->pNP == 0 )
            CNode->NodeStatusCH = NEED_GEM_AIA;
        else
            CNode->NodeStatusCH = NEED_GEM_SIA;
    }

    CNode->TK = pmm->TCc+C_to_K; //25
    CNode->P = pmm->Pc*bar_to_Pa; //1
    //   CNode->IterDone = pmm->IT;
    CNode->IterDone = /*pmm->ITF+*/pmm->IT;   // Now complete number of FIA and IPM iterations
    // values
    CNode->Vs = pmm->VXc*1.e-6; // from cm3 to m3
    // pm.FX is seeded each call with kTotalGibbsEnergyUnset and both solver paths overwrite it,
    // so this branch should be unreachable: it reports an answer whose Gibbs energy was never
    // computed instead of publishing the marker. Checked with == because the marker is assigned
    // verbatim.
    if( pmm->FX == kTotalGibbsEnergyUnset )
        node_logger->error( "packDataBr(): total Gibbs energy is still kTotalGibbsEnergyUnset - the "
                           "solver path that produced NodeStatusCH={} did not set pm.FX, so "
                           "DATABR.Gs, GEM_to_MT()'s p_Gs and any exported -dbr carry a sentinel and "
                           "not an energy. Use TNode::Get_GibbsEnergy() meanwhile; this is a bug.",
                           CNode->NodeStatusCH );
    CNode->Gs = pmm->FX;
    CNode->Hs = pmm->HXc;
    CNode->IC = pmm->IC;
    CNode->pH = pmm->pH;
    CNode->pe = pmm->pe;
    //  CNode->Eh = pmm->FitVar[3];  Bugfix 19.12.2006  KD
    CNode->Eh = pmm->Eh;
    CNode->Ms = pmm->MBX;

    // arrays
    // An absent mixed phase gets a real saturation index in place of the cold-start placeholder.
    if( multi_ptr() )
    {
        try
        {
            multi_ptr()->ReportAbsentPhaseIndexes();
            multi_ptr()->KeepColdAbsentIndexes( CNode->NodeStatusCH == NEED_GEM_AIA );   // set above: the answer of a cold start
        }
        catch( ... ) {}
    }
    for( ii=0; ii<CSD->nPHb; ii++ )
    {  CNode->xPH[ii] = pmm->XF[ CSD->xph[ii] ];
        if( CSD->nAalp >0 )
            CNode->aPH[ii] = pmm->Aalp[ CSD->xph[ii] ]*kg_to_g;
        CNode->omPH[ii] = pmm->Falp[ CSD->xph[ii] ];
    }
    floorParkedAmount.assign( (size_t)CSD->nPHb, -1. );
    for( ii=0; ii<CSD->nPHb; ii++ )
        if( multi_ptr() && multi_ptr()->PhaseFloorParked( CSD->xph[ii] ) )
            floorParkedAmount[(size_t)ii] = CNode->xPH[ii];
    for( ii=0; ii<CSD->nPSb; ii++ )
    {   CNode->vPS[ii] = pmm->FVOL[ CSD->xph[ii] ]/m3_to_cm3;
        CNode->mPS[ii] = pmm->FWGT[ CSD->xph[ii] ]/kg_to_g;
        CNode->xPA[ii] = pmm->XFA[ CSD->xph[ii] ];
        CNode->amru[ii] = pmm->PUL[ CSD->xph[ii] ];
        CNode->amrl[ii] = pmm->PLL[ CSD->xph[ii] ];
    }
    for( ii=0; ii<CSD->nPSb; ii++ )
        for(long int jj=0; jj<CSD->nICb; jj++ )
        { long int   new_ndx= (ii*CSD->nICb)+jj,
                    mul_ndx = ( CSD->xph[ii]*CSD->nIC )+ CSD->xic[jj];
            CNode->bPS[new_ndx] = pmm->BF[ mul_ndx ];
        }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        CNode->xDC[ii] = pmm->X[ CSD->xdc[ii] ];
        CNode->gam[ii] = pmm->Gamma[ CSD->xdc[ii] ];
        CNode->dul[ii] = pmm->DUL[ CSD->xdc[ii] ];// always for GEM2MT init
        CNode->dll[ii] = pmm->DLL[ CSD->xdc[ii] ];// always for GEM2MT init
    }
    for( ii=0; ii<CSD->nICb; ii++ )
    {  CNode->bIC[ii] = pmm->B[ CSD->xic[ii] ]; // always for GEM2MT  init
        CNode->rMB[ii] = pmm->C[ CSD->xic[ii] ];
        CNode->uIC[ii] = pmm->U[ CSD->xic[ii] ];
        CNode->bSP[ii] = pmm->BFC[ CSD->xic[ii] ];
    }
}

// Unpacking work DATABR structure into MULTI
//(GEM IPM work structure): uses DATACH
//  if uPrimalSol is true then the primal solution (vectors x, gamma, IC etc.)
//  will be unpacked - as an option for PIA mode with previous GEM solution from
//  the same node.
//  If uPrimalSol = false then the primal solution data will not be unpacked
//  into the MULTI structure (AIA mode or SIA mode with primal solution retained
//    in the MULTI structure from previous IPM calculation)
void TNode::unpackDataBr( bool uPrimalSol )
{
    long int ii;

    CheckMtparam(); // T or P change detection - moved to here from InitalizeGEM_IPM_Data() 11.10.2012
    pmm->kTau = CNode->Tm;  // added 18.12.14 DK
    pmm->kdT = CNode->dt;   // added 18.12.14 DK

    pmm->TCc = CNode->TK-C_to_K;
    pmm->Tc = CNode->TK;
    pmm->Pc  = CNode->P/bar_to_Pa;
    pmm->VXc = CNode->Vs/1.e-6; // from cm3 to m3
    // Obligatory arrays - always unpacked!
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        pmm->DUL[ CSD->xdc[ii] ] = CNode->dul[ii];
        pmm->DLL[ CSD->xdc[ii] ] = CNode->dll[ii];
        if( pmm->DUL[ CSD->xdc[ii] ] < pmm->DLL[ CSD->xdc[ii] ] )
        {
            Error("unpackDataBr", std::string("Upper kinetic restriction less than the lower one for DC&RC")
                  +char_array_to_string( pmm->SM[CSD->xdc[ii]], MAXDCNAME));
        }
    }
    for( ii=0; ii<CSD->nICb; ii++ )
        pmm->B[ CSD->xic[ii] ] = CNode->bIC[ii];
    if( const std::string bad = BulkAmountError(); !bad.empty() )
        Error( "unpackDataBr", bad );
    for( ii=0; ii<CSD->nPHb; ii++ )
    {
        if( CSD->nAalp > 0 )
            pmm->Aalp[ CSD->xph[ii] ] = CNode->aPH[ii]/kg_to_g;
        pmm->Falp[ CSD->xph[ii] ] = CNode->omPH[ii];
    }

    for( ii=0; ii<CSD->nPHb; ii++ )
    {
        pmm->XF[ CSD->xph[ii] ] = CNode->xPH[ii];
        //pmm->YF[ CSD->xph[ii] ] = CNode->xPH[ii];
    }

    if( !uPrimalSol )
    {
        //  Using primal solution retained in the MULTI structure instead -
        ; // the primal solution data from the DATABR structure are not unpacked

        //   pmm->IT = 0;
    }
    else {   // Unpacking primal solution provided in the node DATABR structure
        pmm->IT = CNode->IterDone; // ?  pmm->ITF+pmm->IT;
        //pmm->IT = 0;
        pmm->MBX = CNode->Ms;
        pmm->IC = CNode->IC;
        pmm->Eh = CNode->Eh;
        for( ii=0; ii<CSD->nDCb; ii++ )
            /*    pmm->X[ CSD->xdc[ii] ] = */
            pmm->Y[ CSD->xdc[ii] ] = CNode->xDC[ii];

        for( ii=0; ii<CSD->nPSb; ii++ )
        {
            //      pmm->FVOL[ CSD->xph[ii] ] = CNode->vPS[ii]*m3_to_cm3;
            //      pmm->FWGT[ CSD->xph[ii] ] = CNode->mPS[ii]*kg_to_g;
            pmm->PUL[ CSD->xph[ii] ] = CNode->amru[ii];
            pmm->PLL[ CSD->xph[ii] ] = CNode->amrl[ii];
        }

        for( ii=0; ii<CSD->nPHb; ii++ )
        {
            pmm->XF[ CSD->xph[ii] ] =
                    pmm->YF[ CSD->xph[ii] ] = this->Ph_Mole(ii);
            pmm->FVOL[ CSD->xph[ii] ] = this->Ph_Volume(ii)*m3_to_cm3;
            pmm->FWGT[ CSD->xph[ii] ] = this->Ph_Mass(ii)*kg_to_g;
        }

        for( long int k=0; k<CSD->nPSb; k++ )
            for(long int i=0; i<CSD->nICb; i++ )
            { long int dbr_ndx= (k*CSD->nICb)+i,
                        mul_ndx = ( CSD->xph[k]*CSD->nIC )+ CSD->xic[i];
                pmm->BF[ mul_ndx ] = CNode->bPS[dbr_ndx];
            }

        for( ii=0; ii<CSD->nPSb; ii++ )
            pmm->XFA[ CSD->xph[ii] ] = pmm->YFA[ CSD->xph[ii] ] = CNode->xPA[ii];

        for( ii=0; ii<CSD->nICb; ii++ )
            pmm->C[ CSD->xic[ii] ] = CNode->rMB[ii];
        for( ii=0; ii<CSD->nICb; ii++ )
            pmm->U[ CSD->xic[ii] ] = CNode->uIC[ii];

        for( ii=0; ii<CSD->nDCb; ii++ )
        {
            pmm->Gamma[ CSD->xdc[ii] ] = CNode->gam[ii];
        }

        long int jb, je = 0;
        for( long int k=0; k<pmm->FIs; k++ )
        { // loop on solution phases
            jb = je;
            je += pmm->L1[ k ];
            // Load activity coeffs for phases-solutions
            for( ii=jb; ii<je; ii++ )
            {
                pmm->lnGam[ii] =  multi_ptr()->PhaseSpecificGamma( ii, jb, je, k, 1L );
            } // ii
        }
    }
    //  End
}


// (9) Optional, for passing the current mass transport time and time step into the work
// DATABR structure (for using it in TKinMet, or tracing/debugging, or in writing DBR files for nodes)
// This call should be used instead of obsolete GEM_set_MT() (provided below for compatibility with older codes)
//
void TNode::GEM_from_MT_time(
        double p_Tm,      // actual total simulation time, s          +       -      -
        double p_dt       // actual time step, s                      +       -      -
        )
{
    CNode->Tm = p_Tm;
    CNode->dt = p_dt;
}

void TNode::GEM_set_MT( // misleading name of the method - use GEM_from_MT_time() instead, see above
                        double p_Tm,      // actual total simulation time, s          +       -      -
                        double p_dt       // actual time step, s                      +       -      -
                        )
{
    CNode->Tm = p_Tm;
    CNode->dt = p_dt;
}

// (7a) Optional, to check if the time step in the work DATABR structure was o.k. for TKinMet calculations,
//  compared with the time step p_dt given before the GEM calculation. Checks the criteria for the validity
//  of time step. If time step was acceptable by a TKinMet model used, returns the actual time step after
//  copying (changed) AMRs into p_dul and p_dll vectors, as well as (changed) specific surface areas of
//  some (kinetically controlled) phases. Otherwise, returns a (smaller) suggested time step, while the
//  p_dul, p_pll, and p_asPH vectors remain unchanged.
//  Returns 0 or a negative number (unchanged p_dul and p_dll), if TKinMet calculations failed.
//
double GEM_to_MT_time(
        double p_dt,       ///< Actual time step, s                                     -       -     (+)   (+)
        double *p_dul,    ///< Upper AMR restrictions to amounts of DC [nDCb]          -       -      +     -
        double *p_dll     ///< Lower AMR restrictions to amounts of DC [nDCb]          -       -      +     -
        );

// (6) Passes (copies) the GEMS3K input data from the work instance of DATABR structure.
//  This call is useful after the GEM_init() (1) and GEM_run() (2) calls to initialize the arrays which keep the
//   chemical data for all nodes used in the mass-transport model.
void TNode::GEM_restore_MT(
        long int  &p_NodeHandle,   // Node identification handle
        long int  &p_NodeStatusCH, // Node status code;  see typedef NODECODECH
        //                                    GEM input output  FMT control
        double &p_TK,      // Temperature T, Kelvin                       +       -      -
        double &p_P,      // Pressure P,  Pa                              +       -      -
        double &p_Vs,     // Volume V of reactive subsystem,  m3         (+)      -      +
        double &p_Ms,     // Mass of reactive subsystem, kg               -       -      +
        double *p_bIC,    // Bulk mole amounts of IC  [nICb]              +       -      -
        double *p_dul,    // Upper restrictions to amounts of DC [nDCb]   +       -      -
        double *p_dll,    // Lower restrictions to amounts of DC [nDCb]   +       -      -
        double *p_asPH    // Specific surface areas of phases,m2/kg[nPHb] +       -      -
        )
{
    long int ii;
    p_NodeHandle = CNode->NodeHandle;
    p_NodeStatusCH = CNode->NodeStatusCH;
    p_TK = CNode->TK;
    p_P = CNode->P;
    p_Vs = CNode->Vs;
    p_Ms = CNode->Ms;
    // Checking if no-LPP IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
        p_bIC[ii] = CNode->bIC[ii];
    for( ii=0; ii<CSD->nDCb; ii++ )
    {  p_dul[ii] = CNode->dul[ii];
        p_dll[ii] = CNode->dll[ii];
    }
    if( CSD->nAalp >0 )
        for( ii=0; ii<CSD->nPHb; ii++ )
            p_asPH[ii] = CNode->aPH[ii];
}

// (6) Passes (copies) the GEMS3K input data from the work instance of DATABR structure.
//  This call is useful after the GEM_init() (1) and GEM_run() (2) calls to initialize the arrays which keep the
//   chemical data for all nodes used in the mass-transport model.
void TNode::GEM_restore_MT(
        long int  &p_NodeHandle,   // Node identification handle
        long int  &p_NodeStatusCH, // Node status code;  see typedef NODECODECH
        //                                    GEM input output  FMT control
        double &p_TK,      // Temperature T, Kelvin                       +       -      -
        double &p_P,      // Pressure P,  Pa                              +       -      -
        double &p_Vs,     // Volume V of reactive subsystem,  m3         (+)      -      +
        double &p_Ms,     // Mass of reactive subsystem, kg               -       -      +
        double *p_bIC,    // Bulk mole amounts of IC  [nICb]              +       -      -
        double *p_dul,    // Upper restrictions to amounts of DC [nDCb]   +       -      -
        double *p_dll,    // Lower restrictions to amounts of DC [nDCb]   +       -      -
        double *p_asPH,   // Specific surface areas of phases,m2/kg[nPHb] +       -      -
        double *p_omPH,  // Stability indices of phases,log10 scale [nPHb] (+)     +      -
        double *p_amru,   // Upper AMRs to masses of sol. phases [nPSb]   +       -      -
        double *p_amrl    // Lower AMRs to masses of sol. phases [nPSb]   +       -      -
        )
{
    long int ii;
    p_NodeHandle = CNode->NodeHandle;
    p_NodeStatusCH = CNode->NodeStatusCH;
    p_TK = CNode->TK;
    p_P = CNode->P;
    p_Vs = CNode->Vs;
    p_Ms = CNode->Ms;
    // Checking if no-LPP IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
        p_bIC[ii] = CNode->bIC[ii];
    for( ii=0; ii<CSD->nDCb; ii++ )
    {  p_dul[ii] = CNode->dul[ii];
        p_dll[ii] = CNode->dll[ii];
    }
    if( CSD->nAalp >0 )
    {  for( ii=0; ii<CSD->nPHb; ii++ )
            p_asPH[ii] = CNode->aPH[ii]; }
    for( ii=0; ii<CSD->nPHb; ii++ )
        p_omPH[ii] = CNode->omPH[ii];
    for( ii=0; ii<CSD->nPSb; ii++ )
    {
        p_amru[ii] = CNode->amru[ii];
        p_amrl[ii] = CNode->amrl[ii];
    }
}

// (7)  Retrieves the GEMIPM2 chemical speciation calculation results from the work DATABR structure instance
//   into memory provided by the mass transport part. Dimensions and order of elements in the arrays must correspond
//   to those in currently existing DATACH memory structure.
void TNode::GEM_to_MT(
        long int &p_NodeHandle,    // Node identification handle
        long int &p_NodeStatusCH,  // Node status code (changed after GEM calculation); see typedef NODECODECH
        long int &p_IterDone,      // Number of iterations performed in the last GEM IPM calculation
        //                                                  GEM input output  FMT control
        // Chemical scalar variables
        double &p_Vs,    // Total volume V of reactive subsystem at given P,T, m3    -      -      +     +
        double &p_Ms,    // Total mass of the reactive subsystem, kg                 -      -      +     +
        double &p_Gs,    // Total Gibbs energy of the reactive subsystem, J          -      -      +     +
        double &p_Hs,    // Total enthalpy of reactive subsystem, J (reserved)       -      -      +     +
        double &p_IC,    // Effective aqueous ionic strength, molal                  -      -      +     +
        double &p_pH,    // pH of aqueous solution                                   -      -      +     +
        double &p_pe,    // pe of aqueous solution                                   -      -      +     +
        double &p_Eh,    // Eh of aqueous solution, V                                -      -      +     +
        // Dynamic data - dimensions see in DATACH.H structure
        double  *p_rMB,  // Mole balance residuals for Independent Components [nICb] -      -       +     +
        double  *p_uIC,  // Dual solution: IC chemical potentials, mol/mol [nICb]    -      -       +     +
        double  *p_xDC,  // Primal solution: DC mole amounts  [nDCb]                 -      -       +     +
        double  *p_gam,  // External activity coefficients of DC [nDCb]              -      -       +     +
        double  *p_xPH,  // Total mole amounts of all phases [nPHb]                  -      -       +     +
        double  *p_vPS,  // Total volumes of multicomponent phases, m3   [nPSb]      -      -       +     +
        double  *p_mPS,  // Total mass of multicomponent phase (carrier),kg [nPSb]   -      -       +     +
        double  *p_bPS,  // Bulk compositions of phases  [nPSb][nICb]                -      -       +     +
        double  *p_xPA,  //Amount of carrier in a multicomponent asymmetric phase[nPSb]-    -       +     +
        double  *p_aPH,  //surface area for phases, m2                           [nPHb]-    -       +     +
        double  *p_bSP   //Bulk composition of all solids, moles [nICb]                -    -       +     +
        )
{
    long int ii;
    p_NodeHandle = CNode->NodeHandle;
    p_NodeStatusCH = CNode->NodeStatusCH;
    p_IterDone = CNode->IterDone;

    p_Vs = CNode->Vs;
    p_Ms = CNode->Ms;
    p_Gs = CNode->Gs;
    p_Hs = CNode->Hs;
    p_IC = CNode->IC;
    p_pH = CNode->pH;
    p_pe = CNode->pe;
    p_Eh = CNode->Eh;

    for( ii=0; ii<CSD->nICb; ii++ )
    {
        p_rMB[ii] = CNode->rMB[ii];
        p_uIC[ii] = CNode->uIC[ii];
        p_bSP[ii] = CNode->bSP[ii];
    }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        p_xDC[ii] = CNode->xDC[ii];
        p_gam[ii] = CNode->gam[ii];
    }
    for( ii=0; ii<CSD->nPHb; ii++ )
    {
        p_xPH[ii] = CNode->xPH[ii];
        p_aPH[ii] = CNode->aPH[ii]*Ph_Mass( ii );  // correction 9.10.2013 DK
    }
    for( ii=0; ii<CSD->nPSb; ii++ )
    {
        p_vPS[ii] = CNode->vPS[ii];
        p_mPS[ii] = CNode->mPS[ii];
        p_xPA[ii] = CNode->xPA[ii];
    }
    for( ii=0; ii<CSD->nPSb*CSD->nICb; ii++ )
        p_bPS[ii] = CNode->bPS[ii];
}

// (8) Loads the GEMS3K input data for a given mass-transport node into the work instance of DATABR structure.
//     This call is usually preceeding the GEM_run() call
void TNode::GEM_from_MT(
        long int  p_NodeHandle,   // Node identification handle
        long int  p_NodeStatusCH, // Node status code (NEED_GEM_SIA or NEED_GEM_AIA)
        //                                              GEM input output  FMT control
        double p_TK,     // Temperature T, Kelvin                            +       -      -
        double p_P,      // Pressure P, Pa                                   +       -      -
        double p_Vs,     // Volume V of reactive subsystem, m3               -       -      +
        double p_Ms,     // Mass of reactive subsystem, kg                   -       -      +
        double *p_bIC,   // Bulk mole amounts of IC [nICb]                   +       -      -
        double *p_dul,   // Upper restrictions to amounts of DC [nDCb]       +       -      -
        double *p_dll,   // Lower restrictions to amounts of DC [nDCb]       +       -      -
        double *p_asPH   // Specific surface areas of phases, m2/kg [nPHb]   +       -      -
        )
{
    long int ii;
    bool useSimplex = false;

    CNode->NodeHandle = p_NodeHandle;
    CNode->NodeStatusCH = p_NodeStatusCH;
    CNode->TK = p_TK;
    CNode->P = p_P;
    CNode->Vs = p_Vs;
    CNode->Ms = p_Ms;
    // Checking if no-LPP IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
    {  //  SD 11/02/05 for test
        //if( fabs(CNode->bIC[ii] - p_bIC[ii] ) > CNode->bIC[ii]*1e-4 ) // bugfix KD 21.11.04
        //     useSimplex = true;
        CNode->bIC[ii] = p_bIC[ii];
    }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        CNode->dul[ii] = p_dul[ii];
        CNode->dll[ii] = p_dll[ii];
    }
    if( CSD->nAalp >0 )
        for( ii=0; ii<CSD->nPHb; ii++ )
            CNode->aPH[ii] = p_asPH[ii];
    if( useSimplex && CNode->NodeStatusCH == NEED_GEM_SIA )
        CNode->NodeStatusCH = NEED_GEM_AIA;
    // Switch only if SIA is selected, leave if LPP AIA is prescribed (KD)
}

//(8a) Loads the GEMS3K input data for a given mass-transport node into the work instance of DATABR structure.
//This overloaded variant uses the xDC speciation vector for setting the
// new bulk chemical composition to be used in the next GEM_run() calculation.
void TNode::GEM_from_MT(
        long int  p_NodeHandle,   // Node identification handle
        long int  p_NodeStatusCH, // Node status code (NEED_GEM_SIA or NEED_GEM_AIA)
        //                                              GEM input output  FMT control
        double p_TK,     // Temperature T, Kelvin                            +       -      -
        double p_P,      // Pressure P, Pa                                   +       -      -
        double p_Vs,     // Volume V of reactive subsystem, m3               -       -      +
        double p_Ms,     // Mass of reactive subsystem, kg                   -       -      +
        double *p_bIC,   // Bulk mole amounts of IC [nICb]                   +       -      -
        double *p_dul,   // Upper restrictions to amounts of DC [nDCb]       +       -      -
        double *p_dll,   // Lower restrictions to amounts of DC [nDCb]       +       -      -
        double *p_asPH,  // Specific surface areas of phases, m2/kg [nPHb]   +       -      -
        double *p_xDC    // Mole amounts of DCs [nDCb] - will be convoluted
        // and added to the bIC GEM input vector (if full speciation
        // and not just increments then p_bIC vector must be zeroed off -
        // it will be calculated from p_xDC and stoichiometry matrix A
        )
{
    long int ii;
    bool useSimplex = false;

    CNode->NodeHandle = p_NodeHandle;
    CNode->NodeStatusCH = p_NodeStatusCH;
    CNode->TK = p_TK;
    CNode->P = p_P;
    CNode->Vs = p_Vs;
    CNode->Ms = p_Ms;
    // Checking if no-simplex IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
    {
        CNode->bIC[ii] = p_bIC[ii];
    }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        CNode->dul[ii] = p_dul[ii];
        CNode->dll[ii] = p_dll[ii];
    }
    if( CSD->nAalp >0 )
        for( ii=0; ii<CSD->nPHb; ii++ )
            CNode->aPH[ii] = p_asPH[ii];
    if( useSimplex && CNode->NodeStatusCH == NEED_GEM_SIA )
        CNode->NodeStatusCH = NEED_GEM_AIA;
    // Switch only if SIA is ordered, leave if simplex is ordered (KD)

    // Optional part - convolution of xDC vector into bIC vector
    if( p_xDC )
    {  long int jj;
        // Correction of bIC vector by convoluting the amounts of DCs
        for( jj=0; jj<CSD->nDCb; jj++ )
            if( p_xDC[jj] > 0.0 )
                for( ii=0; ii<CSD->nICb; ii++ )
                    CNode->bIC[ii] += p_xDC[jj] * DCaJI( jj, ii );
    }
}

//(8b) Loads the GEMS3K input data for a given mass-transport node into the work instance of DATABR structure.
//In addition, provides access to speciation vector p_xDC and DC activity coefficients p_gam that will be used in
// GEM "smart initial approximation" SIA mode if dBR->NodeStatusCH == NEED_GEM_SIA (5) and
// uPrimalSol = true are set for the GEM_run() call (see Section 2) . This works only when the DATACH
//  structure contains a full list of Dependent Components used in GEM IPM2 calculations.
void TNode::GEM_from_MT(
        long int  p_NodeHandle,   // Node identification handle
        long int  p_NodeStatusCH, // Node status code (NEED_GEM_SIA or NEED_GEM_AIA)
        //                                              GEM input output  FMT control
        double p_TK,     // Temperature T, Kelvin                            +       -      -
        double p_P,      // Pressure P, Pa                                   +       -      -
        double p_Vs,     // Volume V of reactive subsystem, m3               -       -      +
        double p_Ms,     // Mass of reactive subsystem, kg                   -       -      +
        double *p_bIC,   // Bulk mole amounts of IC [nICb]                   +       -      -
        double *p_dul,   // Upper restrictions to amounts of DC [nDCb]       +       -      -
        double *p_dll,   // Lower restrictions to amounts of DC [nDCb]       +       -      -
        double *p_asPH,   // Specific surface areas of phases, m2/kg [nPHb]  +       -      -
        double *p_xDC,  // Mole amounts of DCs [nDCb] - old primal soln.     +       -      -
        double *p_gam   // DC activity coefficients [nDCb] - old primal s.   +       -      -
        )
{
    long int ii;

    CNode->NodeHandle = p_NodeHandle;
    CNode->NodeStatusCH = p_NodeStatusCH;
    CNode->TK = p_TK;
    CNode->P = p_P;
    CNode->Vs = p_Vs;
    CNode->Ms = p_Ms;
    // Checking if no-LPP IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
    {
        CNode->bIC[ii] = p_bIC[ii];
    }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        CNode->dul[ii] = p_dul[ii];
        CNode->dll[ii] = p_dll[ii];
    }
    if( CSD->nAalp >0 )
        for( ii=0; ii<CSD->nPHb; ii++ )
            CNode->aPH[ii] = p_asPH[ii];

    // Optional part - copying old primal solution from p_xDC and p_gam vectors
    if( p_xDC && p_gam )
    {
        for( ii=0; ii<CSD->nDCb; ii++ )
        {
            CNode->xDC[ii] = p_xDC[ii];
            CNode->gam[ii] = p_gam[ii];
        }
    }
    else if( CNode->NodeStatusCH == NEED_GEM_SIA )
        CNode->NodeStatusCH = NEED_GEM_AIA;   // no complete old primal solution provided!

    //  Discuss the policy!
    //   if( p_xDC )
    //   {  long int jj;
    //      // Correction of bIC vector by convoluting the amounts of DCs
    //      for( jj=0; jj<CSD->nDCb; jj++ )
    //        if( p_xDC[jj] )
    //          for( ii=0; ii<CSD->nICb; ii++ )
    //            CNode->bIC[ii] += p_xDC[jj] * nodeCH_A( jj, ii );
    //   }

}


// (8c) Loads the GEMS3K input data for a given mass-transport node into the work instance of DATABR structure.
//     This call is usually preceeding the GEM_run() call
void TNode::GEM_from_MT(long int  p_NodeHandle,   // Node identification handle
                        long int  p_NodeStatusCH, // Node status code (NEED_GEM_SIA or NEED_GEM_AIA)
                        //                                              GEM input output  FMT control
                        double p_TK,     // Temperature T, Kelvin                            +       -      -
                        double p_P,      // Pressure P, Pa                                   +       -      -
                        double *p_bIC,   // Bulk mole amounts of IC [nICb]                   +       -      -
                        double *p_dul,   // Upper restrictions to amounts of DC [nDCb]       +       -      -
                        double *p_dll    // Lower restrictions to amounts of DC [nDCb]       +       -      -
                        )
{
    long int ii;
    bool useSimplex = false;

    CNode->NodeHandle = p_NodeHandle;
    CNode->NodeStatusCH = p_NodeStatusCH;
    CNode->TK = p_TK;
    CNode->P = p_P;
    // Checking if no-LPP IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
    {  //  SD 11/02/05 for test
        //if( fabs(CNode->bIC[ii] - p_bIC[ii] ) > CNode->bIC[ii]*1e-4 ) // bugfix KD 21.11.04
        //     useSimplex = true;
        CNode->bIC[ii] = p_bIC[ii];
    }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        CNode->dul[ii] = p_dul[ii];
        CNode->dll[ii] = p_dll[ii];
    }
    if( useSimplex && CNode->NodeStatusCH == NEED_GEM_SIA )
        CNode->NodeStatusCH = NEED_GEM_AIA;
    // Switch only if SIA is selected, leave if LPP AIA is prescribed (KD)
}

// (8d) Loads the GEMS3K input data for a given mass-transport node into the work instance of DATABR structure.
//     This call is usually preceeding the GEM_run() call
void TNode::GEM_from_MT(long int  p_NodeHandle,   // Node identification handle
                        long int  p_NodeStatusCH, // Node status code (NEED_GEM_SIA or NEED_GEM_AIA)
                        //                                              GEM input output  FMT control
                        double p_TK,     // Temperature T, Kelvin                            +       -      -
                        double p_P,      // Pressure P, Pa                                   +       -      -
                        double *p_bIC,   // Bulk mole amounts of IC [nICb]                   +       -      -
                        double *p_dul,   // Upper restrictions to amounts of DC [nDCb]       +       -      -
                        double *p_dll,   // Lower restrictions to amounts of DC [nDCb]       +       -      -
                        double *p_asPH,  // Specific surface areas of phases, m2/kg [nPHb]   +       -      -
                        double *p_omPH,   // Stability indices of phases,log10 scale [nPHb]  (+)      +      -
                        double *p_amru,   // Upper AMR to masses of sol. phases [nPSb]        +       -      -
                        double *p_amrl    // Lower AMR to masses of sol. phases [nPSb]        +       -      -
                        )
{
    long int ii;
    bool useSimplex = false;

    CNode->NodeHandle = p_NodeHandle;
    CNode->NodeStatusCH = p_NodeStatusCH;
    CNode->TK = p_TK;
    CNode->P = p_P;
    // Checking if no-LPP IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
    {  //  SD 11/02/05 for test
        //if( fabs(CNode->bIC[ii] - p_bIC[ii] ) > CNode->bIC[ii]*1e-4 ) // bugfix KD 21.11.04
        //     useSimplex = true;
        CNode->bIC[ii] = p_bIC[ii];
    }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        CNode->dul[ii] = p_dul[ii];
        CNode->dll[ii] = p_dll[ii];
    }
    if( useSimplex && CNode->NodeStatusCH == NEED_GEM_SIA )
        CNode->NodeStatusCH = NEED_GEM_AIA;
    // Switch only if SIA is selected, leave if LPP AIA is prescribed (KD)
    if( CSD->nAalp >0 )
    { for( ii=0; ii<CSD->nPHb; ii++ )
            CNode->aPH[ii] = p_asPH[ii]; }
    for( ii=0; ii<CSD->nPHb; ii++ )
        CNode->omPH[ii] = p_omPH[ii];
    for( ii=0; ii<CSD->nPSb; ii++ )
    {
        CNode->amru[ii] = p_amru[ii];
        CNode->amrl[ii] = p_amrl[ii];
    }
}

//(8e) Loads the GEMS3K input data for a given mass-transport node into the work instance of DATABR structure.
//In addition, provides access to speciation vector p_xDC and DC activity coefficients p_gam that will be used in
// GEM "smart initial approximation" SIA mode if dBR->NodeStatusCH == NEED_GEM_SIA (5) and
// uPrimalSol = true are set for the GEM_run() call (see Section 2) . This works only when the DATACH
//  structure contains a full list of Dependent Components used in GEM IPM2 calculations.
void TNode::GEM_from_MT(
        long int  p_NodeHandle,   // Node identification handle
        long int  p_NodeStatusCH, // Node status code (NEED_GEM_SIA or NEED_GEM_AIA)
        //                                              GEM input output  FMT control
        double p_TK,     // Temperature T, Kelvin                            +       -      -
        double p_P,      // Pressure P, Pa                                   +       -      -
        double p_Vs,     // Volume V of reactive subsystem, m3               -       -      +
        double p_Ms,     // Mass of reactive subsystem, kg                   -       -      +
        double *p_bIC,   // Bulk mole amounts of IC [nICb]                   +       -      -
        double *p_dul,   // Upper restrictions to amounts of DC [nDCb]       +       -      -
        double *p_dll,   // Lower restrictions to amounts of DC [nDCb]       +       -      -
        double *p_asPH,   // Specific surface areas of phases, m2/kg [nPHb]  +       -      -
        double *p_omPH,   // Stability indices of phases,log10 scale [nPHb]  (+)      +      -
        double *p_amru,   //< Upper AMR to masses of sol. phases [nPSb]      +       -      -
        double *p_amrl,   //< Lower AMR to masses of sol. phases [nPSb]      +       -      -
        double *p_xDC,  // Mole amounts of DCs [nDCb] - old primal soln.     +       -      -
        double *p_gam   // DC activity coefficients [nDCb] - old primal s.   +       -      -
        )
{
    long int ii;

    CNode->NodeHandle = p_NodeHandle;
    CNode->NodeStatusCH = p_NodeStatusCH;
    CNode->TK = p_TK;
    CNode->P = p_P;
    CNode->Vs = p_Vs;
    CNode->Ms = p_Ms;
    // Checking if no-LPP IA is Ok
    for( ii=0; ii<CSD->nICb; ii++ )
    {
        CNode->bIC[ii] = p_bIC[ii];
    }
    for( ii=0; ii<CSD->nDCb; ii++ )
    {
        CNode->dul[ii] = p_dul[ii];
        CNode->dll[ii] = p_dll[ii];
    }
    if( CSD->nAalp >0 )
    { for( ii=0; ii<CSD->nPHb; ii++ )
            CNode->aPH[ii] = p_asPH[ii]; }
    for( ii=0; ii<CSD->nPHb; ii++ )
        CNode->omPH[ii] = p_omPH[ii];
    // Optional part - copying old primal solution from p_xDC and p_gam vectors
    if( p_xDC && p_gam )
    {
        for( ii=0; ii<CSD->nDCb; ii++ )
        {
            CNode->xDC[ii] = p_xDC[ii];
            CNode->gam[ii] = p_gam[ii];
        }
    }
    else if( CNode->NodeStatusCH == NEED_GEM_SIA )
        CNode->NodeStatusCH = NEED_GEM_AIA;   // no complete old primal solution provided!

    for( ii=0; ii<CSD->nPSb; ii++ )
    {
        CNode->amru[ii] = p_amru[ii];
        CNode->amrl[ii] = p_amrl[ii];
    }
    //  Discuss the policy!
    //   if( p_xDC )
    //   {  long int jj;
    //      // Correction of bIC vector by convoluting the amounts of DCs
    //      for( jj=0; jj<CSD->nDCb; jj++ )
    //        if( p_xDC[jj] )
    //          for( ii=0; ii<CSD->nICb; ii++ )
    //            CNode->bIC[ii] += p_xDC[jj] * nodeCH_A( jj, ii );
    //   }

}

//-----------------------End of node.cpp--------------------------


