//-------------------------------------------------------------------
// $Id$
//
/// \file ms_multi_format.cpp
/// Implementation of writing/reading IPM, DCH and DBR text I/O files
//
// Copyright (c) 2006-2022 S.Dmytriyeva,D.Kulik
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

#include "v_detail.h"
#include "io_template.h"
#include "io_simdjson.h"
#include "io_keyvalue.h"
#ifdef USE_NLOHMANNJSON
#include "io_nlohmann.h"
#endif
#include "ms_multi.h"
extern const std::string _GEMIPM_version_stamp;


const double R_CONSTANT = 8.31451,
              NA_CONSTANT = 6.0221367e23,
                F_CONSTANT = 96485.309,
                  e_CONSTANT = 1.60217733e-19,
                    k_CONSTANT = 1.380658e-23,
// Conversion factors
                      cal_to_J = 4.184,
                        C_to_K = 273.15,
                          lg_to_ln = GEMS3K_LN10,
                            ln_to_lg = GEMS3K_LOG10E,
                             H2O_mol_to_kg = GEMS3K_H2O_MOL_PER_KG,
                               Min_phys_amount = 1.66e-24;

//===================================================================
// in the arrays below, the first field of each structure contains a string
// which is put into <> to comprise a data object tag, e.g. <IterDone>, in
// free text input files. The second field (0 or 1) denotes whether the data
// object can be skipped from the file (0) and default value(s) can be used,
// or (1) the data object must be always present in the file. The third
// field is used internally and must be set to 0 here. The fourth field contains
// the text of the comment for this data object, optionally written into the
// text-format output IPM file.
//
std::vector<io_formats::outField> MULTI_static_fields =  {  //8
    { "pa_PE" , 0 , 0, 0, "# PE: Flag for using electroneutrality condition in GEM IPM calculations (1 or 0)" },
    { "PV" ,    0 , 0, 0, "# PV: Flag for the volume balance constraint (on Vol IC) for indifferent equilibria at P_Sat (0 or 1)" },
    { "PSOL" ,  0 , 0, 0, "# PSOL: Total number of DCs in liquid hydrocarbon phases (0; reserved)" },
    { "PAalp" , 0 , 0, 0, "# PAalp: Flag for using (+) or ignoring (-) specific surface areas of phases " },
    { "PSigm" , 0 , 0, 0, "# PSigm: Flag for using (+) or ignoring (-) specific surface free energies  " },
    { "Lads" ,  0 , 0, 0, "# Lads: Total number of Dependent Components in sorption phases included into this system" },
    { "FIa" ,   0 , 0, 0, "# FIa: Number of sorption phases included in this system (0 if no sorption phases )" },
    { "FIat" ,  0 , 0, 0, "# FIat: Maximum number of surface types per adsorption phase (if FIa > 0, set FIat = 6)" }
};

std::vector<io_formats::outField> MULTI_dynamic_fields =  { //80
    // write/read dynamic (array) data to/from the text-format IPM file
    {  "sMod",  1 , 0, 0, "# sMod: Codes for TSolMod built-in  models of mixing in multicomponent phases [nPS*8]" },
    {  "LsMod", 1 , 0, 0, "\n# LsMod: Dimensions of TSolMod <IPxPH> and <PMc> data arrays [nPS*3]. In each row (for phase):"
       "\n# [0] number of interaction parameters (rows in <IPx>); [1] max. parameter order (columns in <IPx>);"
       "\n# [2] number of coefficients per interaction parameter in <PMc> array" },
    {  "LsMdc", 1 , 0, 0, "\n# LsMdc: Dimensions of TSolMod <DMc> and <MoiSN> arrays [nPS*3]: In each row (for phase):"
       "\n# [0] number of parameters per component; [1] 0; [2] 0. For multi-site (sublattice) models: "
       "\n#   [1] number of sublattices nS; [2] total number of moieties nM acting in sublattice sites" },
    {  "B",     1 , 0, 0, "# B: Full total bulk composition (vector b), moles [nIC] (will be partially re-written from DBR files)" },
    {  "DCCW",  0 , 0, 0, "# DCCW: internal DC class codes [nDC], will be reset automatically from DCH file content" },
    // DCCW is placeholder - something else can be used here, if needed
    {  "Pparc", 0 , 0, 0, "# Pparc: Partial pressures or fugacities of pure Dependent Components [nDC] (reserved)" },
    {  "fDQF",  0 , 0, 0, "\n# fDQF: DQF parameters of end members or pure gas fugacities, (J/mol/(RT) [nDC]" },
    {  "lnGmf", 0 , 0, 0, "\n# lnGmf: Natural logarithms of DC activity coefficients used at Simplex LP approximation only [nDC]" },
    {  "RLC",   0 , 0, 0, "# RLC: Code of metastability constraints for DCs {L U B (default)} [nDC]" },
    {  "RSC",   0 , 0, 0, "\n# RSC: Units of metastability/kinetic constraints for DCs {M} moles [nDC]" },
    {  "DLL",   0 , 0, 0, "\n# DLL: Lower metastability constraints on DC amounts <xDC>, moles [nDC] (default: 0)" },
    {  "DUL",   0 , 0, 0, "\n# DUL: Upper metastability constraints on DC amounts <xDC>, moles [nDC] (default: 1e6)" },
    {  "Aalp",  0 , 0, 0, "# Aalp: Specific surface areas of phases, m2/g [nPH]" },
    {  "Sigw",  0 , 0, 0, "\n# Sigw: Specific surface free energy for phase-water interface, J/m2 [nPH] (reserved)" },
    {  "Sigg",  0 , 0, 0, "\n# Sigg: Specific surface free energy for phase-gas interface, J/m2 (not yet used) [nPH]" },
    {  "YOF",   0 , 0, 0, "\n# YOF: Surface free energy parameter for phases in J/g (to accomodate for variable phase composition)  [nPH]" },
    {  "Nfsp",  0 , 0, 0, "\n# Nfsp: Fractions of the sorbent specific surface area allocated to surface types [nPS*6]" },
    {  "MASDT", 0 , 0, 0, "\n# MASDT: Total maximum site  density per surface type, mkmol/g [nPS*6]" },
    {  "C1",    0 , 0, 0, "\n# C1: Inner capacitance density parameter C1, F/m2 [nPS*6]" },
    {  "C2",    0 , 0, 0, "\n# C2: Outer capacitance density parameter C2, F/m2 [nPS*6]" },
    {  "C3",    0 , 0, 0, "\n# C3: Third capacitance density parameter C3, F/m2 [nPS*6]" },
    {  "pCh",   0 , 0, 0, "\n# pCh: Density of permanent surface type charge (mkeq/m2) for each surface type on sorption phases [nPS*6]" },
    {  "SATX",  0 , 0, 0, "\n# SATX: Setup of surface sites and species (will be applied separately within each sorption phase) [Lads*4]"
       "\n# [0] surface type; [1] sorbent emd member; [2] surface site in surf. type; [3] surface EDL plane" },
    {  "MASDJ", 0, 0, 0, "\n# MASDJ: Parameters of surface species in surface complexation models [Lads*6]"
       "\n# [0] max site density mmol/g; [1] species charge allocated to 0 plane;"
       "\n# [2] species charge allocated to beta -or third plane; [3] Frumkin isotherm interaction parameter;"
       "\n# [4] denticity or coordination number CN; [5] reserved isoterm parameter" },
    {  "SCM",   0, 0, 0, "\n# SCM: Classifier of built-in electrostatic models applied to surface types in sorption phases [nPS*6]" },
    {  "SACT",  0, 0, 0, "\n# SACT: Classifier of applied SACT equations (isotherm corrections) [Lads]" },
    {  "DCads", 0, 0, 0, "\n# DCads: Classifier of DCs involved in sorption phases [Lads]" },
    // static: GEM IPM v3 numerical tolerances
    { "pa_DB" , 0 , 0, 0,  "# DB: Minimum amount of IC in the bulk composition, moles (except charge Zz) { 1e-17 }"},
    { "pa_DHB", 0 , 0, 0,  "\n# DHB: Maximum allowed relative mass balance residual for ICs { 1e-13 } " },
    { "pa_EPS", 0 , 0, 0,  "\n# EPS: Tolerance of the SolveSimplex() balance residual for ICs { 1e-10 } " },
    { "pa_DK",  0 , 0, 0,  "\n# DK: Tolerance for the Dikin's criterion of IPM convergence { 1e-6 } " },
    { "pa_DF" , 0 , 0, 0,  "\n# DF: Tolerance DF of the stability criterion for a lost phase to be inserted to mass balance { 0.01 } " },
    { "pa_DP",  0 , 0, 0,  "\n# DP: Maximal number of iterations in MassBalanceRefinement MBR() procedure { 130 }"  },
    { "pa_IIM", 0 , 0, 0,  "\n# IIM: Maximum allowed number of iterations in one main GEM IPM descent run { 7000 }" },
    { "pa_PD" , 0 , 0, 0,  "\n# PD: Mode of calculation of DC activity coefficients { 2 } " },
    { "pa_PRD" , 0 , 0, 0, "\n# PRD: Disable (0) or activate (-4 or less- max.dec.exp.for DC amount correction) SpeciationCleanup() { -5 }" },
    { "pa_AG" ,  0 , 0, 0, "\n# AG: Smoothing parameter 1 for non-ideal primal chemical potential increments (-1 to +1) { 1.0 }" },
    { "pa_DGC" , 0 , 0, 0, "\n# DGC: Smoothing parameter 2- exponent in smoothing function (-1 to +1) { 0 or 0.001 for adsorption }" },
    { "pa_PSM" , 0 , 0, 0, "\n# PSM: Level of diagnostic messages { 0- disabled (no ipmlog file); 1- default; 2-including warnings }" },
    { "pa_GAR", 0 , 0, 0, "# GAR: reserved, no effect { 1 }" },
    { "pa_GAH", 0 , 0, 0, "# GAH: reserved, no effect { 1000 }" },
    { "pa_DS",   0 , 0, 0, "\n# DS: Cutoff minimum amount of stable phase in GEM IPM primal solution, moles { 1e-20 }" },
    { "pa_XwMin" , 0 , 0, 0, "# XwMin: Cutoff mole amount of water-solvent for aqueous phase elimination { 1e-13 }" },
    { "pa_ScMin" , 0 , 0, 0, "# ScMin: Cutoff mole amount of solid sorbent for sorption phase elimination { 1e-13 }" },
    { "pa_DcMin" , 0 , 0, 0, "# DcMin: Cutoff mole amount for elimination of DC (species) in multi-component phase { 1e-33 }" },
    { "pa_PhMin" , 0 , 0, 0, "# PhMin: Cutoff mole amount for elimination of solution phases other than aqueous { 1e-20 }" },
    { "pa_ICmin" , 0 , 0, 0, "# ICmin: Cutoff effective molal ionic strength for calculation of aqueous activity coefficients { 1e-5 }" },
    { "pa_PC" ,   0 , 0, 0,  "\n# PC: Mode of Phase Selection: 1 old (Select-2), 2 new (PSSC), default { 2 }" },
    { "pa_DFM" ,  0 , 0, 0,  "# DFM: Tolerance for stability criterion for a phase to be eliminated from mass balance { 0.01 } " },
    { "pa_DFYw" , 0 , 0, 0,  "# DFYw: Insertion mole amount for water-solvent at Simplex()->MBR() bridge { 1e-5 }"},
    { "pa_DFYaq", 0 , 0, 0,  "# DFYaq: Insertion mole amount for aqueous species at Simplex()->MBR() bridge { 1e-5 }"  },
    { "pa_DFYid", 0 , 0, 0,  "\n# DFYid: Insertion mole amount for DCs of ideal solution phases at Simplex()->MBR() bridge { 1e-5 }" },
    { "pa_DFYr" , 0 , 0, 0,  "# DFYr: Insertion mole amount for major DCs in solution phases at Simplex()->MBR()bridge { 1e-5 }" },
    { "pa_DFYh" , 0 , 0, 0,  "# DFYh: Insertion mole amount for junior DCs in solution phases Simplex()->MBR() bridge{ 1e-5 }" },
    { "pa_DFYc" , 0 , 0, 0,  "# DFYc: Insertion mole amount for single-component phase at Simplex()->MBR() bridge { 1e-5 }" },
    { "pa_DFYs",  0 , 0, 0,  "# DFYs: Insertion mole amount for single-component phase in PSSC() algorithm { 1e-6 }" },
    { "pa_DW",    0 , 0, 0,  "# DW: Activate (1) or disable (0) error condition on maximum number of MBR() iterations DP { 1 }" },
    { "pa_DT",    0 , 0, 0,  "# DT: use DHB as relative maximum mass balance cutoff for all ICs (0, default); or for major ICs:"
      "\n# decimal exponent (<-6) applied to DHB cutoff; (1) use DHB also as an absolute cutoff { 1 }" },
    { "pa_GAS",   0 , 0, 0,  "\n# GAS: Threshold for primal-dual chemical potential difference used in SpeciationCleanup() { 0.001 }" },
    { "pa_DG",    0 , 0, 0,  "# Total number of moles used in internal re-scaling of the system (disabled if < 1e-4) { 1000 }" },
    { "pa_DNS" ,  0 , 0, 0,  "# DNS: Standard surface number density, nm-2 for calculating activity of surface species { 12.05 }" },
    { "pa_IEPS" , 0 , 0, 0,  "# IEPS: Tolerance for calculation of surface activity coefficient terms for surface species { 0.001 }" },
    { "pKin" ,    0 , 0, 0,  "\n# pKin: Flag for using metastability constraints on DC amounts in primal GEM solution { 1 } " },
    { "pa_DKIN" , 0 , 0, 0,  "# DKIN: Tolerance for non-trivial metastability constraints on DC amounts, moles { 1e-10 } " },
    { "mui" ,     0 , 0, 0,  "\n# mui: IC indices in parent RMULTS IC list (not used in standalone GEMS3K)" },
    { "muk" ,     0 , 0, 0,  "\n# muk: Phase indices in parent RMULTS Phase list (not used in standalone GEMS3K)" },
    { "muj" ,     0 , 0, 0,  "\n# muj: DC indices in parent RMULTS DC list (not used in standalone GEMS3K)" },
    { "pa_PLLG" , 0 , 0, 0,  "# pa_PLLG: Tolerance for checking divergence in IPM dual solution, 1 to 32001 { 30000 }, 0 disables" },
    { "tMin" ,    0 , 0, 0,  "# tMin: Type of thermodynamic potential to minimize (reserved)" },
    { "dcMod",    0 , 0, 0,  "# dcMod: Codes for PT corrections of DC thermodynamic data [nDC] (reserved)" },
    //TKinMet
    { "kMod",    0 , 0, 0,  "# kMod: Codes for built-in kinetic models [Fi*6]" },
    { "LsKin",    0 , 0, 0,  "# LsKin: number of parallel reactions; of species in activity products; of parameter coeffs in parallel reaction;\n"
      "# of parameters per species; parameter coefficients in As correction; of (separately considered) crystal faces or surface patches ( 1 to 4 ) [Fi][6]" },
    { "LsUpt",    0 , 0, 0,  "# LsUpt: number of uptake kinetics model parameters (coefficients) numpC[k]; (reserved)" },
    { "xICuC",    0 , 0, 0,  "# xICuC: Collected array of IC species indexes used in partition (fractionation) coefficients  ->L1[k]" },
    { "PfFact",    0 , 0, 0,  "# PfFact: form factors for phases (taken from TKinMet or set from TNode) [FI] (reserved)" },
    // TSorpMod stuff
    { "LsESmo",    0 , 0, 0,  "# LsESmo: number of EIL model layers; EIL params per layer; CD coefs per DC; reserved  [Fis][4]" },
    { "LsISmo",    0 , 0, 0,  "# LsISmo: number of surface sites; isotherm coeffs per site; isotherm coeffs per DC; max.denticity of DC [Fis][4]" },
    // TSorpMod & TKinMet stuff
    { "SorMc",    0 , 0, 0,  "# SorMc: Phase-related kinetics and sorption model parameters: [Fis][16]" },
    // TSolMod stuff
    { "LsMdc2",    0 , 0, 0,  "# LsMdc2: [3*FIs] - number of DQF coeffs; reciprocal coeffs per end member" },
    { "LsPhl",    0 , 0, 0,  "# LsPhl: Number of phase links; number of link parameters; [Fi][2]" },
    { "pa_PSTALL", 0 , 0, 0, "# pa_PSTALL: Enable (1) or disable (0) stall detection in MassBalanceRefinement { 1 }" },
    { "pa_OptimaTol", 0 , 0, 0, "# pa_OptimaTol: Optima solver convergence tolerance (optimality error) { 1e-6 }" },
    { "pa_LogBarrierTau", 0 , 0, 0, "# pa_LogBarrierTau: Optima solver: log-barrier weight for pure single-species phases { 1e-16 }" },
    { "pa_OptimaMaxStepRatio", 0 , 0, 0, "# pa_OptimaMaxStepRatio: reserved, no effect { 0 }" },
    { "pa_PhaseHessianFloor", 0 , 0, 0, "# pa_PhaseHessianFloor: Optima solver: eigenvalue floor (fraction of the largest) for the exact curvature block of non-aqueous solution phases; 0 disables it { 0.01 }" },
    { "pa_OptimaStallWindow", 0 , 0, 0, "# pa_OptimaStallWindow: Optima solver: abandon a solve when the best error has not improved over this many iterations; 0 = off { 100 }" },
    { "pa_OptimaMaxSeconds", 0 , 0, 0, "# pa_OptimaMaxSeconds: Optima solver: time limit in seconds for one solve including retries; 0 = off. Results then depend on the machine { 0 }" },
    { "pa_OptimaFDHessian", 0 , 0, 0, "# pa_OptimaFDHessian: Optima solver: 1 = finite-difference Hessian columns, 0 = skip them (cheaper) { 1 }" },
    { "pa_OptimaMoleFracHessian", 0 , 0, 0, "# pa_OptimaMoleFracHessian: Optima solver: ideal-mixing Hessian of non-aqueous solution phases; 0 = diag(1/X), 1 = full mole-fraction Jacobian { 0 }" },
    { "pa_OptimaPhaseCompaction", 0 , 0, 0, "# pa_OptimaPhaseCompaction: reserved, no effect { 0 }" },
    { "pa_OptimaFDHessianDelay", 0 , 0, 0, "# pa_OptimaFDHessianDelay: Optima solver: iterations with the cheap Hessian before the finite-difference columns are used; 0 = no delay { 0 }" },
    { "pa_OptimaDcFloor", 0 , 0, 0, "# pa_OptimaDcFloor: Optima solver: lower bound on species amounts; 0 = derive it from pa_DHB { 0 }" },
    { "pa_MbClassRule", 0 , 0, 0, "# pa_MbClassRule: MassBalanceRefinement: trace/major ratio for a per-class test (relative for trace, absolute for major ICs); 0 = off { 0 }" },
    { "pa_MbTrendPhaseDecay", 0 , 0, 0, "# pa_MbTrendPhaseDecay: reserved, no effect { 0 }" },
    { "pa_OptimaEarlyStabilityAt", 0 , 0, 0, "# pa_OptimaEarlyStabilityAt: Optima solver: end the first attempt early for a phase-stability check; >0 = at that iteration, <0 = after -N consecutive falls of a phase, 0 = auto { 0 }" },
    { "pa_OptimaDimReduce", 0 , 0, 0, "# pa_OptimaDimReduce: Optima solver: species-level dimension reduction; experimental; >0 = on with max passes, 0 or <0 = off { 0 }" },
    { "pa_OptimaDimReduceTol", 0 , 0, 0, "# pa_OptimaDimReduceTol: Optima solver: initial species set of the dimension reduction; >0 = RT threshold, <0 = -m (m x N cheapest species) { 10 }" },
    { "pa_MbPivotSplit", 0 , 0, 0, "# pa_MbPivotSplit: reserved, no effect { 0 }" },
    { "pa_OptimaZeroAbsent", 0 , 0, 0, "# pa_OptimaZeroAbsent: Optima solver: absent species in the answer; 0 = floor amounts, 1 = zero absent phases and rebalance, 2 = floor amounts and repair a failing mass balance, 3 = as 2, then absent phases set to 0 as in the GEMS3K IPM solver { 3 }" },
    { "pa_OptimaReadmitSeed", 0 , 0, 0, "# pa_OptimaReadmitSeed: reserved, no effect { 0 }" },
    { "pa_IpmStallWindow", 0 , 0, 0, "# pa_IpmStallWindow: IPM: accept convergence when energy and composition have stopped changing over this many iterations; 0 = off { 30 }" },
    { "pa_MbReproject", 0 , 0, 0, "# pa_MbReproject: Native solver: repair an unsatisfied mass balance of the answer by projection; 0 = off, 1 = on { 1 }" },
    { "pa_DeterminacyWarn", 0 , 0, 0, "# pa_DeterminacyWarn: Native solver: warn when a phase amount is determined by the energy only to worse than this relative uncertainty; 0 = off { 0.01 }" },
    { "pa_ColdRetryNudges", 0 , 0, 0, "# pa_ColdRetryNudges: Native solver: retry a failed cold (AIA) call at up to this many 1e-15 nudges of the bulk composition, then finish at the exact one; 0 = off { 4 }" },
    { "pa_OptimaPreSolveFirstIters", 0 , 0, 0, "# pa_OptimaPreSolveFirstIters: Optima solver: iteration budget per pass of the dimension reduction first attempt; 0 = off { 6000 }" },
    { "pa_LpDualFillout", 0 , 0, 0, "# pa_LpDualFillout: reserved, no effect { 0 }" },
    { "pa_FilloutBudget", 0 , 0, 0, "# pa_FilloutBudget: Native solver, cold start: max change of each element mass balance by the initial fill-out, as a fraction of its bulk amount; 0 = off { 0 }" },
    { "pa_StabTPD", 0 , 0, 0, "# pa_StabTPD: Tangent-plane stability check of absent solution phases, reported in the trace only; 0 = off, 1 = report { 1 }" },
    { "pa_IpmAugmentedKKT", 0 , 0, 0, "# pa_IpmAugmentedKKT: IPM main loop linear solve; 0 = normal equations, 1 = augmented system by LU, 2 = same by QR least squares { 2 }" },
    { "pa_IpmLoopTweaks", 0 , 0, 0, "# pa_IpmLoopTweaks: reserved, no effect { 0 }" },
    { "pa_OptimaLineSearch", 0 , 0, 0, "# pa_OptimaLineSearch: Optima solver: line search trigger factor; 0 = off, <0 = only when re-running a failed call { 1.5 }" },
    { "pa_OptimaFDDiagFloor", 0 , 0, 0, "# pa_OptimaFDDiagFloor: reserved, no effect { 0 }" },
    { "pa_OptimaLSStallEscape", 0 , 0, 0, "# pa_OptimaLSStallEscape: Optima solver: with the line search on, take the full step after this many line searches without progress; 0 = off { 10 }" },
    { "pa_OptimaLSWindow", 0 , 0, 0, "# pa_OptimaLSWindow: reserved, no effect { 0 }" },
    { "pa_OptimaLSRejectWorse", 0 , 0, 0, "# pa_OptimaLSRejectWorse: Optima solver: discard a line search that ends no better than it started and take the full step; 0 = off, 1 = on { 0 }" },
    { "pa_OptimaTpdAccept", 0 , 0, 0, "# pa_OptimaTpdAccept: Optima solver: accept a non-converged state when no absent phase fails a tangent-plane check by more than this; 0 = off { 1e-6 }" },
    { "pa_OptimaCgSeed", 0 , 0, 0, "# pa_OptimaCgSeed: Optima solver: cold-start guess by column generation, value = tangent-plane tolerance; 0 = off { 1e-6 }" },
    { "pa_OptimaColdRetry", 0 , 0, 0, "# pa_OptimaColdRetry: Optima solver: re-solve a failed warm call (SOP/SHP) cold; 0 = off, 1 = after the full budget, 2 = fail fast { 2 }" },
    { "pa_OptimaFinish", 0 , 0, 0, "# pa_OptimaFinish: Optima solver: finish a non-converged call by Newton on the fixed phase set; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaAcceptRepair", 0 , 0, 0, "# pa_OptimaAcceptRepair: Optima solver: with pa_OptimaTpdAccept, repair a failing mass balance and re-test; 0 = off, 1 = on { 0 }" },
    { "pa_NativeOptimaFinish", 0 , 0, 0, "# pa_NativeOptimaFinish: native solver: when a trace solid phase still tends to grow, finish with Optima and keep the better answer; most Optima iterations allowed, 0 = off { 500 }" },
    { "pa_OptimaCollapseCheck", 0 , 0, 0, "# pa_OptimaCollapseCheck: Optima solver: when checking the answer, judge a vanished phase by its pure species; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaFastFirst", 0 , 0, 0, "# pa_OptimaFastFirst: Optima solver: a cold call first tries a quick solve, then the normal one if needed; most iterations of the quick try, 0 = off { 60 }" },
    { "pa_OptimaFloorCurvature", 0 , 0, 0, "# pa_OptimaFloorCurvature: Optima solver: exact curvature of ln(amount) for solution species near the floor; 0 = off, 1 = on, 2 = full mixing block, 3 = on, plus the full block on vanishing phases { 3 }" },
    { "pa_OptimaEmptySolvent", 0 , 0, 0, "# pa_OptimaEmptySolvent: Optima solver: a cold start with no water gets water added; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaTpdVeto", 0 , 0, 0, "# pa_OptimaTpdVeto: Optima solver: an answer is not accepted while a vanished solution phase should form; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaEmptyPreSolveSkip", 0 , 0, 0, "# pa_OptimaEmptyPreSolveSkip: Optima solver: retries of a call skip the reduced pre-solve once it found nothing; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaTwinReadmit", 0 , 0, 0, "# pa_OptimaTwinReadmit: Optima solver: a twin phase switched off during the solve is tried again if it should form; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaDryRetry", 0 , 0, 0, "# pa_OptimaDryRetry: Optima solver: a solve that dries out the aqueous phase is retried from a water-first start; 0 = off, 1 = on { 0 }" },
    { "pa_OptimaCallCap", 0 , 0, 0, "# pa_OptimaCallCap: Optima solver: most iterations one call may use before it is retried at nudged compositions; 0 = no cap, -1 = by system size, N = N { 0 }" },
    { "pa_OptimaCapNudges", 0 , 0, 0, "# pa_OptimaCapNudges: Optima solver: nudged retries of a call that hit its cap, then one try without the cap { 3 }" },
    { "pa_OptimaFinishFirst", 0 , 0, 0, "# pa_OptimaFinishFirst: Optima solver: a stalled failed solve first tries the Newton finish before re-solving; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaFastFrozen", 0 , 0, 0, "# pa_OptimaFastFrozen: Optima solver: the quick first try stops after this many steps that moved only at rounding level; 0 = off { 3 }" },
    { "pa_OptimaFastDiverge", 0 , 0, 0, "# pa_OptimaFastDiverge: Optima solver: the quick first try stops when its energy jumped and its error stays this many times above its earlier low; 0 = off { 10 }" },
    { "pa_OptimaRedoxFree", 0 , 0, 0, "# pa_OptimaRedoxFree: Optima solver: check whether nothing in the bulk fixes the redox level; 0 = off, 1 = log it, 2 = also aim at pe 4 when no pH/Eh target is set { 1 }" },
    { "pa_OptimaFastRises", 0 , 0, 0, "# pa_OptimaFastRises: Optima solver: the quick first try stops once its energy went up by more than 1 % on this many steps; 0 = off { 10 }" },
    { "pa_OptimaPreSolveSeed", 0 , 0, 0, "# pa_OptimaPreSolveSeed: Optima solver: start the pre-solve from the linear-Gibbs solution, capped; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaColdLevel", 0 , 0, 0, "# pa_OptimaColdLevel: Optima solver: without a pre-solve, start a cold call from the linear-Gibbs solution; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaLevelStart", 0 , 0, 0, "# pa_OptimaLevelStart: Optima solver: level systems of condensed phases first and start from that answer; 0 = off, 1 = on { 1 }" },
    { "pa_OptimaFastCollapse", 0 , 0, 0, "# pa_OptimaFastCollapse: Optima solver: the quick first try stops at once when its energy grew to more than this many times its start; 0 = off { 1000 }" },
    { "pa_OptimaFrozenCut", 0 , 0, 0, "# pa_OptimaFrozenCut: Optima solver: the full solve hands over to the finish once energy and error stayed unchanged for this many steps; 0 = off { 20 }" },
    { "pa_OptimaDryOut", 0 , 0, 0, "# pa_OptimaDryOut: Optima solver: when the water runs out, take the water phase out and solve the solids alone; 0 = off, 1 = on { 0 }" },
    { "pa_OptimaTailStop", 0 , 0, 0, "# pa_OptimaTailStop: Optima solver: stop after this many steps with unchanged energy and only trace error left, then check the point; 0 = off { 100 }" },
    { "pa_OptimaTailStopWarm", 0 , 0, 0, "# pa_OptimaTailStopWarm: Optima solver: the same on a warm call; 0 = off { 10 }" },
    { "pa_OptimaTailDryOnly", 0 , 0, 0, "# pa_OptimaTailDryOnly: Optima solver: where the tail stop acts; 0 = always, 1 = after the water phase was taken out, 2 = also in a warm call left with error only on vanished solid solutions, 3 = as 2 also in a cold call, 4 = as 3 and the hold also after a phase-selection solve { 4 }" },
    { "pa_OptimaWaterKeep", 0 , 0, 0, "# pa_OptimaWaterKeep: Optima solver: 1 = keep a converged answer when the water retry fails; 2 = also skip that retry after a checked dry answer; 0 = off { 2 }" },
    { "pa_OptimaSnapLeaving", 0 , 0, 0, "# pa_OptimaSnapLeaving: Optima solver, warm calls: put a species on its floor after it has limited the step this many times in a row on its way to zero; 0 = off { 2 }" },
    { "pa_OptimaPartialPivLU", 0 , 0, 0, "# pa_OptimaPartialPivLU: Optima solver: use the faster partial-pivot LU for a linear system of at least this size, falling back to full pivoting when an equation would be dropped; 0 = off { 80 }" },
    { "pa_IpmQrSortPivot", 0 , 0, 0, "# pa_IpmQrSortPivot: native solver (pa_IpmAugmentedKKT = 2): for a step with at least this many active species, sort the rows of its least-squares system by size and factorise it with column pivoting; 0 = off { 100 }" },
    { "pa_OptimaLSWarmTrials", 0 , 0, 0, "# pa_OptimaLSWarmTrials: Optima solver, warm calls: the line search tries at most this many step lengths; 0 = off (Optima's own 20) { 5 }" },
    { "pa_TpdStrongBasins", 0 , 0, 0, "# pa_TpdStrongBasins: phase-stability check, thorough search: try every start once and follow only the corner, ideal and uniform starts and this many best separate ones; 0 = follow every start { 4 }" },
    { "pa_IpmLevelStart", 0 , 0, 0, "# pa_IpmLevelStart: native solver, cold calls without aqueous, gas or sorption mixtures: start from the leveled solution; 2 = also leave out mixed phases it shows cannot form; a failed call is solved again from the ordinary start; 0 = off { 2 }" },
    { "pa_OptimaFastAcceptCut", 0 , 0, 0, "# pa_OptimaFastAcceptCut: Optima solver, cold calls: keep a quick first try that used up its step cap but ended OK, when no missing phase would form; 0 = off { 1 }" },
    { "pa_OptimaLevelFinish", 0 , 0, 0, "# pa_OptimaLevelFinish: Optima solver, cold calls: run the Newton finish on a leveled start with mixed phases and start Optima from its result; 0 = off { 2 }" },
    { "pa_IpmNoProgress", 0 , 0, 0, "# pa_IpmNoProgress: native solver: stop when the energy has not improved over this many iterations and let the Optima finish take over; 0 = off { 500 }" },
    { "pa_OptimaFDPureSkip", 0 , 0, 0, "# pa_OptimaFDPureSkip: Optima solver: skip the activity call for the Hessian column of a pure-phase species (it is zero); 0 = off { 1 }" },
    { "pa_OptimaFinishStall", 0 , 0, 0, "# pa_OptimaFinishStall: Optima solver: stop the Newton finish when, over this many steps, its largest reduced gradient has not halved, G has not fallen and its step has stayed within 1 %; 0 = off { 15 }" },
    { "pa_OptimaTraceRespread", 0 , 0, 0, "# pa_OptimaTraceRespread: Optima solver: spread a trace element whose species floors exceed its amount over its solution species from the converged potentials; 0 = off { 1 }" },
    { "pa_FailRescue", 0 , 0, 0, "# pa_FailRescue: retry a failed or bad call in steps (warm restart, nudges, walk, looser settings, other solver), each finished at the exact composition; 2 = also return the best balanced attempt as bad; 0 = off { 2 }" },
    { "pa_RescueWalkSteps", 0 , 0, 0, "# pa_RescueWalkSteps: number of steps of the walk from the previous answer in pa_FailRescue; 0 = no walk { 8 }" },
    { "pa_RescueBudget", 0 , 0, 0, "# pa_RescueBudget: after the call has used this many iterations, pa_FailRescue skips steps 1-4 (the other solver still runs); 0 = no limit { 100000 }" },
    { "pa_OptimaStallNetFactor", 0 , 0, 0, "# pa_OptimaStallNetFactor: Optima solver: the last re-solve after a stall gets at most this many times the iterations of the stalled solve (at least 2000); 0 = the normal limit { 5 }" },
    { "pa_IpmTwinSplit", 0 , 0, 0, "# pa_IpmTwinSplit: IPM solver: after a warm call, two copies of a solid solution at one composition are checked for a split; if one is found (lower by more than this, RT per mole), the call is solved again cold; 0 = off { 1e-6 }" },
    { "pa_OptimaTwinLabel", 0 , 0, 0, "# pa_OptimaTwinLabel: Optima: two present copies of one solid solution swap their amounts when the other copy's major end-members fit better; G does not change; 0 = off, 1 = on, 2 = also when only one copy is present { 2 }" },
    { "pa_PhaseSmoothing", 0 , 0, 0, "# pa_PhaseSmoothing: IPM solver: damping of the activity terms of a non-ideal phase between iterations; 1 = by the phase's own non-ideality in solid and melt solutions, only when a correction changes direction (aqueous, sorption and polyelectrolyte phases keep pa_AG/pa_DGC), 0 = the pa_AG/pa_DGC rule { 1 }" },
    { "pa_IpmBalanceStep", 0 , 0, 0, "# pa_IpmBalanceStep: IPM solver: after each step, add the step part that restores the mass balance; 2 = own scaled factor, trace species left out, 3 = as 2 only when outside tolerance, 1 = factor of the step, 0 = off { 3 }" },
    { "pa_PsscCleanupBudget", 0 , 0, 0, "# pa_PsscCleanupBudget: phase selection: a zeroed species of a present solution phase is raised by at most what the bulk can supply; 3 = as 2, and an oversaturated trace pure phase is filled to saturation; 2 = shared budget, no raise from a mole fraction above 1; 1 = budget per raise; 0 = off { 3 }" },
    { "pa_DcMinMolecule", 0 , 0, 0, "# pa_DcMinMolecule: IPM solver, cold calls: a species is cut to zero only below one molecule in real moles, not below pa_DcMin; 1 = on, 0 = off { 0 }" },
    { "pa_IpmJumpAhead", 0 , 0, 0, "# pa_IpmJumpAhead: IPM solver: after two steps in one direction that shrink at a steady ratio, try a longer step and keep it only if the energy falls; 2 = only at the end of a solve, 1 = always, 0 = off { 2 }" },
    { "pa_OptimaJumpAhead", 0 , 0, 0, "# pa_OptimaJumpAhead: Optima solver: after two steps in one direction that shrink at a steady ratio, try a longer step that crosses no bound and keep it only if the error falls; 1 = on, 0 = off { 1 }" },
    { "pa_TracePolish", 0 , 0, 0, "# pa_TracePolish: IPM solver: after the solve, each trace element (below this fraction of the system) is solved again with the other potentials fixed; 0 = off { 1e-5 }" },
    { "pa_IpmWarmAbsent", 0 , 0, 0, "# pa_IpmWarmAbsent: IPM solver: after a warm call, an absent solid solution is checked with its exact stability index; if it is supersaturated, the call is solved again cold; 0 = off { 2 }" },
    { "pa_IpmFullStep", 0 , 0, 0, "# pa_IpmFullStep: IPM solver: when the convergence criterion falls below this value and no amount limits the step, the full step is taken without the step-length search; 0 = off { 1e-4 }" },
    { "pa_IpmKktCond", 0 , 0, 0, "# pa_IpmKktCond: IPM solver (pa_IpmAugmentedKKT > 0): the small normal-equation system is used when its condition estimate is below this value, else the augmented solve; 0 = always the augmented solve { 3e9 }" },
    { "pa_IpmQrGivens", 0 , 0, 0, "# pa_IpmQrGivens: IPM solver (pa_IpmQrSortPivot): a large step of a system with at least this many elements is solved row by row with Givens rotations; 0 = off { 20 }" },
    { "pa_SatTest", 0 , 0, 0, "# pa_SatTest: GEMS3K IPM solver: a solid that phase selection inserted in this call and that is then undersaturated by more than this value (log10) is removed again, once per call; 0 = off { 1e-4 }" },
    { "pa_OptimaCopySwap", 0 , 0, 0, "# pa_OptimaCopySwap: Optima solver (AOP/SOP, HOP/SHP): when one of two copies of a solid solution (same end-member formulas and standard energies) holds the phase, its amounts are moved to the other copy and solved warm once; the lower G is kept; 0 = off { 1 }" },
    { "pa_IpmTwinLabel", 0 , 0, 0, "# pa_IpmTwinLabel: GEMS3K IPM solver: a solid solution held by one of two identical copies is put into the copy whose major end-members fit its composition best; G does not change; 0 = off { 1 }" },
    { "pa_NoWaterLogO2", 0 , 0, 0, "# pa_NoWaterLogO2: a system without an aqueous phase where nothing fixes the redox level and O2 is a gas species is solved with the O2 fugacity fixed at 10^value bar (native calls use the Optima path); 0 = off { -20 }" },
    { "pa_IpmNoProgressNoSS", 0 , 0, 0, "# pa_IpmNoProgressNoSS: native solver: the no-progress wait (pa_IpmNoProgress) used while no solid solution is present; 0 = always pa_IpmNoProgress { 100 }" },
    { "pa_OptimaTpdReseed", 0 , 0, 0, "# pa_OptimaTpdReseed: Optima solver: a solid solution that holds almost nothing but would lower G at another composition is put there and solved once; the lower G is kept; 0 = off { 1 }" },
    { "pa_OptimaExactActivity", 0 , 0, 0, "# pa_OptimaExactActivity: Optima solver: Hessian columns of solution species from the activity model's exact derivatives. 1 = exact where the finite-difference step is small, the model's secant near the floor; 2 = exact everywhere; 0 = finite differences (default 1)" },
    { "pa_OptimaHydDissolve", 0 , 0, 0, "# pa_OptimaHydDissolve: Optima solver: when the water phase is absent but would form, the smallest hydrated solid gives its water to it for one solve; 0 = off { 1 }" },
    { "pa_OptimaWaterCap", 0 , 0, 0, "# pa_OptimaWaterCap: Optima solver: water outweighed by its solutes is put back once in the phase-selection loop, with no solid holding more than half of it for that solve; 0 = off { 1 }" },
    { "pa_OptimaStallWindowWarm", 0 , 0, 0, "# pa_OptimaStallWindowWarm: Optima solver: a warm call waits at least this many steps before the stall window fires; 0 = as a cold call { 200 }" },
    { "pa_OptimaEarlyCapWait", 0 , 0, 0, "# pa_OptimaEarlyCapWait: Optima solver: in a cold call the early cap waits up to this many steps while the error still falls; 0 = off { 100 }" },
    { "pa_OptimaColdTieSeed", 0 , 0, 0, "# pa_OptimaColdTieSeed: Optima solver: in the cold start, a member whose price ties the linear start starts at most at this fraction of its phase amount; 0 = off { 1e-6 }" },
    { "pa_OptimaFinishPolish", 0 , 0, 0, "# pa_OptimaFinishPolish: Optima solver: an answer from the finishing step gets one short solve from that point, kept if it converges; 0 = off { 1 }" },
    { "pa_NativeFinishTarget", 0 , 0, 0, "# pa_NativeFinishTarget: GEMS3K IPM solver: the Optima finish of a native call also runs when a pH or Eh target is stored (without the target); 0 = off { 1 }" },
    { "pa_OptimaLSSkipHessian", 0 , 0, 0, "# pa_OptimaLSSkipHessian: Optima solver: a line-search trial point is evaluated without the Hessian; 0 = off { 1 }" },
    { "pa_OptimaDryTrapFloor", 0 , 0, 0, "# pa_OptimaDryTrapFloor: Optima solver: a concentrated-brine solve stuck with almost no water is solved again with the water kept at or above this fraction of what the bulk can form, lowered to the model's valid molality, then freed; 0 = off { 0.01 }" },
    { "pa_IpmBrineDryStart", 0 , 0, 0, "# pa_IpmBrineDryStart: GEMS3K IPM solver, brine water only: a start with less water than this fraction of the most water the bulk can form gets its water raised to that fraction. 0 = off { 0.01 }" },
    { "pa_HopLegCap", 0 , 0, 0, "# pa_HopLegCap: HOP/SHP without a pH or Eh target: the Optima part after a converged GEMS3K IPM result stops after this many steps; its point is kept if it passed the acceptance test with a lower G, else the GEMS3K IPM result is reported as OK; the same applies when the Optima part stalls or ends at a higher G; 0 = off { 1500 }" },
    { "pa_HopAcceptRepair", 0 , 0, 0, "# pa_HopAcceptRepair: HOP/SHP: the Optima part that starts from a converged GEMS3K IPM result may correct a small element-balance error before its acceptance test; 0 = off { 1 }" },
    { "pa_HopNoProgTargets", 0 , 0, 0, "# pa_HopNoProgTargets: HOP/SHP: the no-progress stop of the GEMS3K IPM part (pa_IpmNoProgress) also works with a pH or Eh target; 0 = off { 1 }" },
    { "pa_HopPHAgree", 0 , 0, 0, "# pa_HopPHAgree: HOP/SHP: an Optima result with an extreme pH is kept when the GEMS3K IPM result has a pH within this value; 0 = off { 0.05 }" },
    { "pa_OptimaPolishGiveUp", 0 , 0, 0, "# pa_OptimaPolishGiveUp: Optima finish polish: it stops after this many steps without halving its optimality error, and the finish answer is kept. 0 = off { 10 }" },
    { "pa_IpmWarmMbrOptima", 0 , 0, 0, "# pa_IpmWarmMbrOptima: GEMS3K IPM solver, warm start: when the mass balance refinement fails after a phase change, Optima continues from that state before a cold start is tried. 0 = off { 1 }" },
    { "pa_FixedAmountCheck", 0 , 0, 0, "# pa_FixedAmountCheck: A call whose species lower limits need more of an element than the bulk composition holds ends at once with an input error. 0 = off { 1 }" },
    { "pa_NativeRescueCap", 0 , 0, 0, "# pa_NativeRescueCap: GEMS3K IPM solver: the first Optima attempt after a stop without progress gets this step limit (at least pa_NativeOptimaFinish). 0 = pa_NativeOptimaFinish { 2000 }" },
    { "pa_OptimaStallNetFloor", 0 , 0, 0, "# pa_OptimaStallNetFloor: Optima: the smallest step limit of the last re-solve after a stall (pa_OptimaStallNetFactor sets the multiple of the stall step). Default 1000 { 1000 }" },
    { "pa_OptimaNetDefer", 0 , 0, 0, "# pa_OptimaNetDefer: Optima part of an AIA/SIA call without an aqueous phase: the last re-solve after a stall runs only in a second try of the call, made when the call fails. 0 = off { 1 }" },
    { "pa_OptimaStallReseed", 0 , 0, 0, "# pa_OptimaStallReseed: Optima, cold start: when the first solve stalls, a nearly empty non-ideal solid solution that would lower G at another composition is put there and solved again at once. 0 = off { 1 }" },
    { "pa_OptimaTwinProbe", 0 , 0, 0, "# pa_OptimaTwinProbe: Optima, cold start, no aqueous phase, two non-ideal solid solutions with the same end-members: the first solve stops at this step for the check of pa_OptimaStallReseed. 0 = off { 50 }" },
    { "pa_OptimaFinishSkip", 0 , 0, 0, "# pa_OptimaFinishSkip: Optima: after a converged solve with a free species at trace level, the finish is skipped when the reduced gradient of every such species is below this value; 0 = off { 1e-6 }" },
    { "pa_SitWaterActivity", 0 , 0, 0, "# pa_SitWaterActivity: SIT aqueous model: 1 = water activity from the SIT osmotic coefficient (NEA TDB), 0 = ideal water { 1 }" },
    { "pa_DaviesWaterActivity", 0 , 0, 0, "# pa_DaviesWaterActivity: Davies aqueous model: 1 = water term -0.3 A I^2 of the 0.3 I part (Gibbs-Duhem), 0 = old term { 1 }" },
    { "pa_SitNeutralSelf", 0 , 0, 0, "# pa_SitNeutralSelf: SIT aqueous model: 1 = a neutral species with itself counts as Pitzer lambda(n,n), 0 = skipped { 1 }" },
    { "pa_SitMolalScale", 0 , 0, 0, "# pa_SitMolalScale: SIT aqueous model: 1 = molal convention of the Pitzer model (no non-log term), 0 = asymmetric convention { 1 }" },
    { "pa_SystemWaterMass", 0 , 0, 0, "# pa_SystemWaterMass: aqueous models: 1 = molar mass of water of the system (as the molalities), 0 = constant 18.01528 { 1 }" },
    { "pa_OptimaTailTraceTpd", 0 , 0, 0, "# pa_OptimaTailTraceTpd: Optima solver, tail-stop answer: 1 = a mixed solid with a trace amount also gets the stability search, 0 = only a mixed solid with all members on their floor { 1 }" },
    { "pa_OptimaDryTrapStall", 0 , 0, 0, "# pa_OptimaDryTrapStall: Optima solver, retry after the dry trap: 1 = a stage stopped by the stall check counts as failed, 0 = only its own result counts { 1 }" },
    { "pa_OptimaWaterGuard", 0 , 0, 0, "# pa_OptimaWaterGuard: Optima solver, retry after the dry trap: weight of the water term -w ln n(H2O) in a solve from the last step before the water fell; 0 = off { 1 }" },
    { "pa_OptimaLowRankSolve", 0 , 0, 0, "# pa_OptimaLowRankSolve: Optima solver, Newton step: 1 = the Hessian is split into its diagonal and a few columns, and a small system is solved (fast for large aqueous phases); 0 = the dense solve { 1 }" },
    { "pa_OptimaWaterGuardEarly", 0 , 0, 0, "# pa_OptimaWaterGuardEarly: Optima solver, brines: 1 = after one step cut the water more than 5-fold, stop as soon as the water is 100-fold lower and run the water guard at once; 0 = wait for the dry-trap check { 1 }" },
    { "pa_WarmFloorSeed", 0 , 0, 0, "# pa_WarmFloorSeed: GEMS3K IPM solver, warm start: 1 = species that the last Optima answer set to 0 start from their floor amount; 0 = they start at 0; 2 = as 1, but a pure phase far from saturation (index -1 or lower) starts at 0 { 2 }" },
    { "pa_IpmTraceSolidWeight", 0 , 0, 0, "# pa_IpmTraceSolidWeight: GEMS3K IPM solver: a present pure solid that still tends to grow is weighted as if it held at least this fraction of the total amount, so a trace amount reaches saturation; 0 = off { 1e-5 }" },
    { "pa_IpmWaterLost", 0 , 0, 0, "# pa_IpmWaterLost: GEMS3K IPM solver, phase check: an aqueous phase with less water than the minimum is put back if liquid water would form; 0 = off { 1 }" },
    { "pa_AqActivityPrimal", 0 , 0, 0, "# pa_AqActivityPrimal: GEMS3K IPM solver: when the activities of dissolved species disagree with molality times activity coefficient, the activities and the pH are taken from the amounts; 0 = off { 1 }" },
    { "pa_PsscLimitBounds", 0 , 0, 0, "# pa_PsscLimitBounds: GEMS3K IPM solver, phase check: a species limit bounds the amount of its phase; a phase with a lower limit above 0 is put in with at least that amount; 0 = such phases are not inserted { 2 }" },
    { "pa_IpmMolalEnergy", 0 , 0, 0, "# pa_IpmMolalEnergy: GEMS3K IPM solver: for an aqueous phase on the molality scale (Pitzer, SIT), the step-length search uses the Gibbs energy of that scale and the convergence test is 10 times tighter; 0 = the energy of the asymmetric scale { 1 }" },
    { "pa_OptimaIdealExact", 0 , 0, 0, "# pa_OptimaIdealExact: Optima Hessian: an ideal solid solution or ideal gas mixture gets its exact column (ideal mixing) instead of finite differences; 0 = finite differences { 1 }" },
    { "pa_OptimaSolutionSecant", 0 , 0, 0, "# pa_OptimaSolutionSecant: Optima Hessian: an end-member near zero in a solution with exact derivatives gets its finite-difference column from that phase's model alone; 0 = a full activity call { 1 }" },
    { "pa_IpmTraceSolidStop", 0 , 0, 0, "# pa_IpmTraceSolidStop: GEMS3K IPM solver: the solve stops only when every present pure solid that still tends to grow has log10 SI below this value, whatever its amount; 0 = amount-weighted test only { 1e-5 }" },
    { "pa_OptimaFloorFit", 0 , 0, 0, "# pa_OptimaFloorFit: Optima: an element with less material than its species need at the floor amount lowers the floor by factors of 10 until it fits, not below this value; 0 = off" },
    { "pa_OptimaHelperTol", 0 , 0, 0, "# pa_OptimaHelperTol: an Optima call that serves the GEMS3K IPM solver (finish, rescue, HOP leg) converges to at least this tolerance; 0 = pa_OptimaTol" },
    { "pa_OptimaDenseRetry", 0 , 0, 0, "# pa_OptimaDenseRetry: Optima: an answer from the low-rank Newton step that leaves out a phase with a stability index above pa_DF is solved again cold with the dense step; the lower G is kept; 0 = off { 1 }" },
    { "pa_PhaseSmoothingMin", 0 , 0, 0, "# pa_PhaseSmoothingMin: GEMS3K IPM solver: in a mixed phase other than aqueous, sorption and polyelectrolyte, a change of a chemical potential term is smoothed only from this size { 1e-7 }" },
    { "pa_AqSmoothingMin", 0 , 0, 0, "# pa_AqSmoothingMin: GEMS3K IPM solver: in the aqueous, sorption and polyelectrolyte phases, a change of a chemical potential term is smoothed only from this size { 1e-5 }" },
    { "pa_OptimaTailRepair", 0 , 0, 0, "# pa_OptimaTailRepair: Optima: after a tail stop, the mass-balance repair of an accepted answer stays allowed in the solves that follow; 0 = off { 1 }" },
    { "pa_PhaseSmoothingNear", 0 , 0, 0, "# pa_PhaseSmoothingNear: GEMS3K IPM solver: pa_PhaseSmoothingMin acts only when the convergence criterion is below this value; 0 = always { 1e-4 }" },
    { "pa_PhaseSmoothingFlips", 0 , 0, 0, "# pa_PhaseSmoothingFlips: GEMS3K IPM solver: pa_PhaseSmoothingMin acts on a species only after its change flipped sign this many times in a row; 0 = no such condition { 3 }" },
    { "pa_IpmColdAbsent", 0 , 0, 0, "# pa_IpmColdAbsent: GEMS3K IPM solver: after a cold call that ends OK, an absent solid solution with a stability index above 0.0001 at its own best composition is seeded and solved once with Optima; the lower G is kept; 0 = off { 1 }" },
    { "pa_OptimaWarmFloorPin", 0 , 0, 0, "# pa_OptimaWarmFloorPin: Optima: on a warm call, a species whose last amount was at most this many times the floor starts at the floor; 0 = off { 10 }" },
    { "pa_OptimaLSWarm", 0 , 0, 0, "# pa_OptimaLSWarm: Optima: 1 = the line search also runs on plain warm calls; 0 = not there (cold calls and legs from the GEMS3K IPM solver keep it) { 1 }" },
    { "pa_OptimaKeepMassCheck", 0 , 0, 0, "# pa_OptimaKeepMassCheck: an Optima answer replaces the GEMS3K IPM answer (finish, HOP/SHP leg) only if it keeps the mass balance; 0 = off { 1 }" },
    { "pa_OptimaWarmFloorPinSteady", 0 , 0, 0, "# pa_OptimaWarmFloorPinSteady: Optima: on a warm call, a species that did not fall since the last warm call starts at the floor only up to this many times the floor { 3 }" },
    { "pa_OptimaRescaleRepair", 0 , 0, 0, "# pa_OptimaRescaleRepair: Optima: when the return to external units alone breaks an element balance, the amounts are projected back; 0 = off { 1 }" },
    { "pa_OptimaReuse", 0 , 0, 0, "# pa_OptimaReuse: Optima keeps the results of the first update when a second update is at the same point; 0 = off { 1 }" },
    { "pa_OptimaSurfaceCap", 0 , 0, 0, "# pa_OptimaSurfaceCap: AOP and SOP with a surface phase: Optima steps before the GEMS3K IPM solver takes over; 0 = off { 500 }" },
    { "pa_DaviesMolalScale", 0 , 0, 0, "# pa_DaviesMolalScale: Davies aqueous model: 1 = molal convention of the Pitzer model (no non-log term), 0 = asymmetric convention { 1 }" },
    { "pa_HelgesonPublished", 0 , 0, 0, "# pa_HelgesonPublished: Helgeson aqueous model: 1 = published form (mole fraction scale), 0 = the solver adds the non-log term, as before 5.4.7 { 0 }" },
    { "pa_LevelCopySplit", 0 , 0, 0, "# pa_LevelCopySplit: cold start from the leveled solution: 1 = two compositions of one phase start in two copies of it, 0 = in one copy { 1 }" }
};


//===================================================================

/// Writing structure MULTI (GEM IPM work structure)
template<typename TIO>
void TMultiBase::to_text_file_gemipm( TIO& out_format, bool addMui,
                                      bool with_comments, bool brief_mode )
{
    const BASE_PARAM *pa_p = base_param();
    bool _comment = with_comments;
    char PAalp;
    char PSigm;
    get_PAalp_PSigm( PAalp, PSigm);

    out_format.put_head( GEMS3KGenerator::gen_ipm_name( out_format.set_name() ), "ipm");
    io_formats::TPrintArrays<TIO>  prar1( 8, MULTI_static_fields, out_format );
    io_formats::TPrintArrays<TIO>  prar( 243, MULTI_dynamic_fields, out_format );

    // set up array flags for permanent fields
    if( !( pm.FIs > 0 && pm.Ls > 0 ) )
    {
        prar.setNoAlws( (long int)(f_sMod ) );
        prar.setNoAlws( f_LsMod );
        prar.setNoAlws( f_LsMdc );
    }
    if( PSigm == S_OFF )
    {
        prar.setNoAlws( f_Sigw);
        prar.setNoAlws( f_Sigg);
    }
    if( !( pm.FIat > 0 &&  pm.FIs > 0 ) )
    { /* ADSORPTION AND ION EXCHANGE */
        prar.setNoAlws( f_Nfsp);
        prar.setNoAlws( f_MASDT);
        prar.setNoAlws( f_C1 );
        prar.setNoAlws( f_C2 );
        prar.setNoAlws( f_C3 );
        prar.setNoAlws( f_pCh );
        prar.setNoAlws( f_SATX );
        prar.setNoAlws( f_MASDJ );
        prar.setNoAlws( f_SCM );
        prar.setNoAlws( f_SACT );
        prar.setNoAlws( f_DCads );
    }

    if( _comment )
    {
        prar.writeComment( _comment, std::string("# ") + _GEMIPM_version_stamp );
        // << "# File: " << path << endl;
        prar.writeComment( _comment, "# Comments can be marked with # $ ; as the first character in the line");
        prar.writeComment( _comment, "# IPM text input file for the internal GEM IPM-3 kernel data");
        prar.writeComment( _comment, "# (should be read after the DCH file and before DBR files)\n");
        prar.writeComment( _comment, "# ID key of the initial chemical system definition");
    }

    prar.addField( "ID_key", char_array_to_string(pm.stkey, EQ_RKLEN));

    if( _comment )
        prar.writeComment( _comment, "\n## (1) Flags that affect memory allocation");

    if(!brief_mode || pa_p->PE != pa_p_.PE )
        prar1.writeField(f_pa_PE, pa_p->PE, _comment, false  );

    //   ff << "# Do not know if this stuff is really necessary" << endl;
    //   ff << "# 'GWAT'         55.50837344" << endl;
    //   ff << left << setw(12) << "<GWAT> " <<  right << setw(8) << pm.GWAT << endl;

    prar1.writeField(f_PV, pm.PV, _comment, brief_mode  );
    prar1.writeField(f_PSOL, pm.PSOL, _comment, brief_mode  );

    prar1.writeField(f_PAalp, PAalp, _comment, brief_mode  );
    prar1.writeField(f_PSigm, PSigm, _comment, brief_mode  );

    if( !brief_mode || pm.FIat > 0 || pm.Lads > 0 )
    {
        if( _comment )
            prar.writeComment( _comment, "## (2) Dimensionalities that affect memory allocation");
        prar1.writeField(f_Lads, pm.Lads, _comment, false  );
        prar1.writeField(f_FIa, pm.FIa, _comment, false  );
        prar1.writeField(f_FIat,  pm.FIat, _comment, false  );

        //   ff << left << setw(12) << "<sitNc> " <<  right << setw(8) << pm.sitNcat << endl;
        //   ff << left << setw(12) << "<sitNa> " <<  right << setw(8) << pm.sitNan << endl;
    } // brief_mode

    prar.writeComment( true, "\n<END_DIM>\n");

    // static data not affected by dimensionalities
    if( _comment )
    {
        prar.writeComment( _comment, "## (3) Numerical controls and tolerances of GEM IPM-3 kernel");
        prar.writeComment( _comment,"#      - Need to be changed only in special cases (see gems3k_ipm.html)");
    }

    if( !brief_mode || !essentiallyEqual(pa_p->DB, pa_p_.DB ) )
        prar.writeField(f_pa_DB, pa_p->DB, _comment, false  );
    if( !brief_mode || !essentiallyEqual(pa_p->DHB, pa_p_.DHB ) )
        prar.writeField(f_pa_DHB, pa_p->DHB, _comment, false  );
    if( !brief_mode || !essentiallyEqual(pa_p->EPS, pa_p_.EPS ) )
        prar.writeField(f_pa_EPS, pa_p->EPS, _comment, false  );
    if( !brief_mode || !essentiallyEqual(pa_p->DK, pa_p_.DK ) )
        prar.writeField(f_pa_DK, pa_p->DK, _comment, false  );
    if( !brief_mode || !essentiallyEqual(pa_p->DS, pa_p_.DS ) )
        prar.writeField(f_pa_DS,  pa_p->DS, _comment, false  );
    if( !brief_mode || !essentiallyEqual(pa_p->DF, pa_p_.DF ) )
        prar.writeField(f_pa_DF, pa_p->DF, _comment, false  );
    if( !brief_mode || !essentiallyEqual(pa_p->DFM, pa_p_.DFM ) )
        prar.writeField(f_pa_DFM,  pa_p->DFM, _comment, false  );
    if(!brief_mode || pa_p->DP != pa_p_.DP )
        prar.writeField(f_pa_DP,  pa_p->DP, _comment, false  );
    if(!brief_mode || pa_p->IIM != pa_p_.IIM )
        prar.writeField(f_pa_IIM,  pa_p->IIM, _comment, false  );
    if(!brief_mode || pa_p->PD != pa_p_.PD )
        prar.writeField(f_pa_PD,  pa_p->PD, _comment, false  );
    if(!brief_mode || pa_p->PRD != pa_p_.PRD )
        prar.writeField(f_pa_PRD,  pa_p->PRD, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->AG, pa_p_.AG ) )
        prar.writeField(f_pa_AG,  pa_p->AG, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DGC, pa_p_.DGC ) )
        prar.writeField(f_pa_DGC,  pa_p->DGC, _comment, false  );
    if(!brief_mode || pa_p->PSM != pa_p_.PSM )
        prar.writeField(f_pa_PSM,  pa_p->PSM, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->GAR, pa_p_.GAR ) )
        prar.writeField(f_pa_GAR,  pa_p->GAR, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->GAH, pa_p_.GAH ) )
        prar.writeField(f_pa_GAH,  pa_p->GAH, _comment, false  );

    if(!brief_mode)
        if( _comment )
        {
            prar.writeComment( _comment, "\n# X*Min: Cutoff amounts for elimination of unstable species ans phases from mass balance");
        }

    if(!brief_mode || !essentiallyEqual(pa_p->XwMin, pa_p_.XwMin ) )
        prar.writeField(f_pa_XwMin,  pa_p->XwMin, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->ScMin, pa_p_.ScMin ) )
        prar.writeField(f_pa_ScMin,  pa_p->ScMin, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DcMin, pa_p_.DcMin ) )
        prar.writeField(f_pa_DcMin,  pa_p->DcMin, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->PhMin, pa_p_.PhMin ) )
        prar.writeField(f_pa_PhMin,  pa_p->PhMin, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->ICmin, pa_p_.ICmin ))
        prar.writeField(f_pa_ICmin,  pa_p->ICmin, _comment, false  );
    if(!brief_mode || pa_p->PC != pa_p_.PC )
        prar.writeField(f_pa_PC,  pa_p->PC, _comment, false  );

    if( _comment )
        prar.writeComment( _comment, "# DFY: Insertion mole amounts used after the LPP AIA and in PhaseSelection() algorithm\n");

    if(!brief_mode || !essentiallyEqual(pa_p->DFYw, pa_p_.DFYw ) )
        prar.writeField(f_pa_DFYw,  pa_p->DFYw, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DFYaq, pa_p_.DFYaq) )
        prar.writeField(f_pa_DFYaq,  pa_p->DFYaq, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DFYid, pa_p_.DFYid ) )
        prar.writeField(f_pa_DFYid,  pa_p->DFYid, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DFYr, pa_p_.DFYr ) )
        prar.writeField(f_pa_DFYr,  pa_p->DFYr, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DFYh, pa_p_.DFYh ) )
        prar.writeField(f_pa_DFYh,  pa_p->DFYh, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DFYc, pa_p_.DFYc ) )
        prar.writeField(f_pa_DFYc,  pa_p->DFYc, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DFYs, pa_p_.DFYs ) )
        prar.writeField(f_pa_DFYs,  pa_p->DFYs, _comment, false  );

    if( _comment )
        prar.writeComment( _comment, "# Tolerances and controls of the high-precision IPM-3 algorithm ");

    if(!brief_mode || pa_p->DW != pa_p_.DW )
        prar.writeField(f_pa_DW,  pa_p->DW, _comment, false  );
    if(!brief_mode || pa_p->DT != pa_p_.DT )
        prar.writeField(f_pa_DT,  pa_p->DT, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->GAS, pa_p_.GAS ) )
        prar.writeField(f_pa_GAS,  pa_p->GAS, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DG, pa_p_.DG ) )
        prar.writeField(f_pa_DG,  pa_p->DG, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DNS, pa_p_.DNS ) )
        prar.writeField(f_pa_DNS, pa_p->DNS, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->IEPS, pa_p_.IEPS) )
        prar.writeField(f_pa_IEPS, pa_p->IEPS, _comment, false  );
    prar.writeField(f_pKin, pm.PLIM, _comment, brief_mode  );
    if(!brief_mode || !essentiallyEqual(pa_p->DKIN, pa_p_.DKIN ) )
        prar.writeField(f_pa_DKIN, pa_p->DKIN, _comment, false  );
    if(!brief_mode || pa_p->PLLG != pa_p_.PLLG )
        prar.writeField(f_pa_PLLG, pa_p->PLLG, _comment, false  );
    // Settings for testing and tuning are written only when they differ from the default; user settings always.
    if( pa_p->PSTALL != pa_p_.PSTALL )
        prar.writeField(f_pa_PSTALL, pa_p->PSTALL, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->OptimaTol, pa_p_.OptimaTol) )
        prar.writeField(f_pa_OptimaTol, pa_p->OptimaTol, _comment, false  );
    if( !essentiallyEqual(pa_p->LogBarrierTau, pa_p_.LogBarrierTau) )
        prar.writeField(f_pa_LogBarrierTau, pa_p->LogBarrierTau, _comment, false  );
    if( !essentiallyEqual(pa_p->OptimaMaxStepRatio, pa_p_.OptimaMaxStepRatio) )
        prar.writeField(f_pa_OptimaMaxStepRatio, pa_p->OptimaMaxStepRatio, _comment, false  );
    if( !essentiallyEqual(pa_p->PhaseHessianFloor, pa_p_.PhaseHessianFloor) )
        prar.writeField(f_pa_PhaseHessianFloor, pa_p->PhaseHessianFloor, _comment, false  );
    if( pa_p->OptimaStallWindow != pa_p_.OptimaStallWindow )
        prar.writeField(f_pa_OptimaStallWindow, pa_p->OptimaStallWindow, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->OptimaMaxSeconds, pa_p_.OptimaMaxSeconds) )
        prar.writeField(f_pa_OptimaMaxSeconds, pa_p->OptimaMaxSeconds, _comment, false  );
    if( pa_p->OptimaFDHessian != pa_p_.OptimaFDHessian )
        prar.writeField(f_pa_OptimaFDHessian, pa_p->OptimaFDHessian, _comment, false  );
    if( pa_p->OptimaMoleFracHessian != pa_p_.OptimaMoleFracHessian )
        prar.writeField(f_pa_OptimaMoleFracHessian, pa_p->OptimaMoleFracHessian, _comment, false  );
    if( pa_p->OptimaPhaseCompaction != pa_p_.OptimaPhaseCompaction )
        prar.writeField(f_pa_OptimaPhaseCompaction, pa_p->OptimaPhaseCompaction, _comment, false  );
    if( pa_p->OptimaFDHessianDelay != pa_p_.OptimaFDHessianDelay )
        prar.writeField(f_pa_OptimaFDHessianDelay, pa_p->OptimaFDHessianDelay, _comment, false  );
    if( !essentiallyEqual(pa_p->OptimaDcFloor, pa_p_.OptimaDcFloor) )
        prar.writeField(f_pa_OptimaDcFloor, pa_p->OptimaDcFloor, _comment, false  );
    if( !essentiallyEqual(pa_p->MbClassRule, pa_p_.MbClassRule) )
        prar.writeField(f_pa_MbClassRule, pa_p->MbClassRule, _comment, false  );
    if( pa_p->MbTrendPhaseDecay != pa_p_.MbTrendPhaseDecay )
        prar.writeField(f_pa_MbTrendPhaseDecay, pa_p->MbTrendPhaseDecay, _comment, false  );
    if( pa_p->OptimaEarlyStabilityAt != pa_p_.OptimaEarlyStabilityAt )
        prar.writeField(f_pa_OptimaEarlyStabilityAt, pa_p->OptimaEarlyStabilityAt, _comment, false  );
    if(!brief_mode || pa_p->OptimaDimReduce != pa_p_.OptimaDimReduce )
        prar.writeField(f_pa_OptimaDimReduce, pa_p->OptimaDimReduce, _comment, false  );
    if( !essentiallyEqual(pa_p->OptimaDimReduceTol, pa_p_.OptimaDimReduceTol) )
        prar.writeField(f_pa_OptimaDimReduceTol, pa_p->OptimaDimReduceTol, _comment, false  );
    if( pa_p->MbPivotSplit != pa_p_.MbPivotSplit )
        prar.writeField(f_pa_MbPivotSplit, pa_p->MbPivotSplit, _comment, false  );
    if(!brief_mode || pa_p->OptimaZeroAbsent != pa_p_.OptimaZeroAbsent )
        prar.writeField(f_pa_OptimaZeroAbsent, pa_p->OptimaZeroAbsent, _comment, false  );
    if( !essentiallyEqual(pa_p->OptimaReadmitSeed, pa_p_.OptimaReadmitSeed) )
        prar.writeField(f_pa_OptimaReadmitSeed, pa_p->OptimaReadmitSeed, _comment, false  );
    if( pa_p->IpmStallWindow != pa_p_.IpmStallWindow )
        prar.writeField(f_pa_IpmStallWindow, pa_p->IpmStallWindow, _comment, false  );
    if( pa_p->MbReproject != pa_p_.MbReproject )
        prar.writeField(f_pa_MbReproject, pa_p->MbReproject, _comment, false  );
    if(!brief_mode || !essentiallyEqual(pa_p->DeterminacyWarn, pa_p_.DeterminacyWarn) )
        prar.writeField(f_pa_DeterminacyWarn, pa_p->DeterminacyWarn, _comment, false  );
    if( pa_p->ColdRetryNudges != pa_p_.ColdRetryNudges )
        prar.writeField(f_pa_ColdRetryNudges, pa_p->ColdRetryNudges, _comment, false  );
    if( pa_p->OptimaPreSolveFirstIters != pa_p_.OptimaPreSolveFirstIters )
        prar.writeField(f_pa_OptimaPreSolveFirstIters, pa_p->OptimaPreSolveFirstIters, _comment, false  );
    if( pa_p->LpDualFillout != pa_p_.LpDualFillout )
        prar.writeField(f_pa_LpDualFillout, pa_p->LpDualFillout, _comment, false  );
    if( !essentiallyEqual(pa_p->FilloutBudget, pa_p_.FilloutBudget) )
        prar.writeField(f_pa_FilloutBudget, pa_p->FilloutBudget, _comment, false  );
    if( pa_p->StabTPD != pa_p_.StabTPD )
        prar.writeField(f_pa_StabTPD, pa_p->StabTPD, _comment, false  );
    if( pa_p->IpmAugmentedKKT != pa_p_.IpmAugmentedKKT )
        prar.writeField(f_pa_IpmAugmentedKKT, pa_p->IpmAugmentedKKT, _comment, false  );
    if( pa_p->IpmLoopTweaks != pa_p_.IpmLoopTweaks )
        prar.writeField(f_pa_IpmLoopTweaks, pa_p->IpmLoopTweaks, _comment, false  );
    if( !essentiallyEqual(pa_p->OptimaLineSearch, pa_p_.OptimaLineSearch) )
        prar.writeField(f_pa_OptimaLineSearch, pa_p->OptimaLineSearch, _comment, false  );
    if( pa_p->OptimaFDDiagFloor != pa_p_.OptimaFDDiagFloor )
        prar.writeField(f_pa_OptimaFDDiagFloor, pa_p->OptimaFDDiagFloor, _comment, false  );
    if( pa_p->OptimaLSStallEscape != pa_p_.OptimaLSStallEscape )
        prar.writeField(f_pa_OptimaLSStallEscape, pa_p->OptimaLSStallEscape, _comment, false  );
    if( pa_p->OptimaLSWindow != pa_p_.OptimaLSWindow )
        prar.writeField(f_pa_OptimaLSWindow, pa_p->OptimaLSWindow, _comment, false  );
    if( pa_p->OptimaLSRejectWorse != pa_p_.OptimaLSRejectWorse )
        prar.writeField(f_pa_OptimaLSRejectWorse, pa_p->OptimaLSRejectWorse, _comment, false  );
    if( !essentiallyEqual(pa_p->OptimaTpdAccept, pa_p_.OptimaTpdAccept) )
        prar.writeField(f_pa_OptimaTpdAccept, pa_p->OptimaTpdAccept, _comment, false  );
    if( !essentiallyEqual(pa_p->OptimaCgSeed, pa_p_.OptimaCgSeed) )
        prar.writeField(f_pa_OptimaCgSeed, pa_p->OptimaCgSeed, _comment, false  );
    if(!brief_mode || pa_p->OptimaColdRetry != pa_p_.OptimaColdRetry )
        prar.writeField(f_pa_OptimaColdRetry, pa_p->OptimaColdRetry, _comment, false  );
    if( pa_p->OptimaFinish != pa_p_.OptimaFinish )
        prar.writeField(f_pa_OptimaFinish, pa_p->OptimaFinish, _comment, false  );
    if(!brief_mode || pa_p->OptimaAcceptRepair != pa_p_.OptimaAcceptRepair )
        prar.writeField(f_pa_OptimaAcceptRepair, pa_p->OptimaAcceptRepair, _comment, false  );
    if( pa_p->NativeOptimaFinish != pa_p_.NativeOptimaFinish )
        prar.writeField(f_pa_NativeOptimaFinish, pa_p->NativeOptimaFinish, _comment, false  );
    if( pa_p->OptimaCollapseCheck != pa_p_.OptimaCollapseCheck )
        prar.writeField(f_pa_OptimaCollapseCheck, pa_p->OptimaCollapseCheck, _comment, false  );
    if( pa_p->OptimaFastFirst != pa_p_.OptimaFastFirst )
        prar.writeField(f_pa_OptimaFastFirst, pa_p->OptimaFastFirst, _comment, false  );
    if( pa_p->OptimaFloorCurvature != pa_p_.OptimaFloorCurvature )
        prar.writeField(f_pa_OptimaFloorCurvature, pa_p->OptimaFloorCurvature, _comment, false  );
    if( pa_p->OptimaEmptySolvent != pa_p_.OptimaEmptySolvent )
        prar.writeField(f_pa_OptimaEmptySolvent, pa_p->OptimaEmptySolvent, _comment, false  );
    if( pa_p->OptimaTpdVeto != pa_p_.OptimaTpdVeto )
        prar.writeField(f_pa_OptimaTpdVeto, pa_p->OptimaTpdVeto, _comment, false  );
    if( pa_p->OptimaEmptyPreSolveSkip != pa_p_.OptimaEmptyPreSolveSkip )
        prar.writeField(f_pa_OptimaEmptyPreSolveSkip, pa_p->OptimaEmptyPreSolveSkip, _comment, false  );
    if( pa_p->OptimaTwinReadmit != pa_p_.OptimaTwinReadmit )
        prar.writeField(f_pa_OptimaTwinReadmit, pa_p->OptimaTwinReadmit, _comment, false  );
    if( pa_p->OptimaDryRetry != pa_p_.OptimaDryRetry )
        prar.writeField(f_pa_OptimaDryRetry, pa_p->OptimaDryRetry, _comment, false  );
    if(!brief_mode || pa_p->OptimaCallCap != pa_p_.OptimaCallCap )
        prar.writeField(f_pa_OptimaCallCap, pa_p->OptimaCallCap, _comment, false  );
    if( pa_p->OptimaCapNudges != pa_p_.OptimaCapNudges )
        prar.writeField(f_pa_OptimaCapNudges, pa_p->OptimaCapNudges, _comment, false  );
    if( pa_p->OptimaFinishFirst != pa_p_.OptimaFinishFirst )
        prar.writeField(f_pa_OptimaFinishFirst, pa_p->OptimaFinishFirst, _comment, false  );
    if( pa_p->OptimaFastFrozen != pa_p_.OptimaFastFrozen )
        prar.writeField(f_pa_OptimaFastFrozen, pa_p->OptimaFastFrozen, _comment, false  );
    if( pa_p->OptimaFastDiverge != pa_p_.OptimaFastDiverge )
        prar.writeField(f_pa_OptimaFastDiverge, pa_p->OptimaFastDiverge, _comment, false  );
    if(!brief_mode || pa_p->OptimaRedoxFree != pa_p_.OptimaRedoxFree )
        prar.writeField(f_pa_OptimaRedoxFree, pa_p->OptimaRedoxFree, _comment, false  );
    if( pa_p->OptimaFastRises != pa_p_.OptimaFastRises )
        prar.writeField(f_pa_OptimaFastRises, pa_p->OptimaFastRises, _comment, false  );
    if( pa_p->OptimaPreSolveSeed != pa_p_.OptimaPreSolveSeed )
        prar.writeField(f_pa_OptimaPreSolveSeed, pa_p->OptimaPreSolveSeed, _comment, false  );
    if( pa_p->OptimaColdLevel != pa_p_.OptimaColdLevel )
        prar.writeField(f_pa_OptimaColdLevel, pa_p->OptimaColdLevel, _comment, false  );
    if( pa_p->OptimaLevelStart != pa_p_.OptimaLevelStart )
        prar.writeField(f_pa_OptimaLevelStart, pa_p->OptimaLevelStart, _comment, false  );
    if( pa_p->OptimaFastCollapse != pa_p_.OptimaFastCollapse )
        prar.writeField(f_pa_OptimaFastCollapse, pa_p->OptimaFastCollapse, _comment, false  );
    if( pa_p->OptimaFrozenCut != pa_p_.OptimaFrozenCut )
        prar.writeField(f_pa_OptimaFrozenCut, pa_p->OptimaFrozenCut, _comment, false  );
    if(!brief_mode || pa_p->OptimaDryOut != pa_p_.OptimaDryOut )
        prar.writeField(f_pa_OptimaDryOut, pa_p->OptimaDryOut, _comment, false  );
    if( pa_p->OptimaTailStop != pa_p_.OptimaTailStop )
        prar.writeField(f_pa_OptimaTailStop, pa_p->OptimaTailStop, _comment, false  );
    if( pa_p->OptimaTailStopWarm != pa_p_.OptimaTailStopWarm )
        prar.writeField(f_pa_OptimaTailStopWarm, pa_p->OptimaTailStopWarm, _comment, false  );
    if( pa_p->OptimaTailDryOnly != pa_p_.OptimaTailDryOnly )
        prar.writeField(f_pa_OptimaTailDryOnly, pa_p->OptimaTailDryOnly, _comment, false  );
    if( pa_p->OptimaWaterKeep != pa_p_.OptimaWaterKeep )
        prar.writeField(f_pa_OptimaWaterKeep, pa_p->OptimaWaterKeep, _comment, false  );
    if( pa_p->OptimaSnapLeaving != pa_p_.OptimaSnapLeaving )
        prar.writeField(f_pa_OptimaSnapLeaving, pa_p->OptimaSnapLeaving, _comment, false  );
    if( pa_p->OptimaPartialPivLU != pa_p_.OptimaPartialPivLU )
        prar.writeField(f_pa_OptimaPartialPivLU, pa_p->OptimaPartialPivLU, _comment, false  );
    if( pa_p->IpmQrSortPivot != pa_p_.IpmQrSortPivot )
        prar.writeField(f_pa_IpmQrSortPivot, pa_p->IpmQrSortPivot, _comment, false  );
    if( pa_p->OptimaLSWarmTrials != pa_p_.OptimaLSWarmTrials )
        prar.writeField(f_pa_OptimaLSWarmTrials, pa_p->OptimaLSWarmTrials, _comment, false  );
    if( pa_p->TpdStrongBasins != pa_p_.TpdStrongBasins )
        prar.writeField(f_pa_TpdStrongBasins, pa_p->TpdStrongBasins, _comment, false  );
    if( pa_p->IpmLevelStart != pa_p_.IpmLevelStart )
        prar.writeField(f_pa_IpmLevelStart, pa_p->IpmLevelStart, _comment, false  );
    if( pa_p->OptimaFastAcceptCut != pa_p_.OptimaFastAcceptCut )
        prar.writeField(f_pa_OptimaFastAcceptCut, pa_p->OptimaFastAcceptCut, _comment, false  );
    if( pa_p->OptimaLevelFinish != pa_p_.OptimaLevelFinish )
        prar.writeField(f_pa_OptimaLevelFinish, pa_p->OptimaLevelFinish, _comment, false  );
    if( pa_p->IpmNoProgress != pa_p_.IpmNoProgress )
        prar.writeField(f_pa_IpmNoProgress, pa_p->IpmNoProgress, _comment, false  );
    if( pa_p->OptimaFDPureSkip != pa_p_.OptimaFDPureSkip )
        prar.writeField(f_pa_OptimaFDPureSkip, pa_p->OptimaFDPureSkip, _comment, false  );
    if( pa_p->OptimaFinishStall != pa_p_.OptimaFinishStall )
        prar.writeField(f_pa_OptimaFinishStall, pa_p->OptimaFinishStall, _comment, false  );
    if( pa_p->OptimaTraceRespread != pa_p_.OptimaTraceRespread )
        prar.writeField(f_pa_OptimaTraceRespread, pa_p->OptimaTraceRespread, _comment, false  );
    if(!brief_mode || pa_p->FailRescue != pa_p_.FailRescue )
        prar.writeField(f_pa_FailRescue, pa_p->FailRescue, _comment, false  );
    if( pa_p->RescueWalkSteps != pa_p_.RescueWalkSteps )
        prar.writeField(f_pa_RescueWalkSteps, pa_p->RescueWalkSteps, _comment, false  );
    if( pa_p->RescueBudget != pa_p_.RescueBudget )
        prar.writeField(f_pa_RescueBudget, pa_p->RescueBudget, _comment, false  );
    if( pa_p->OptimaStallNetFactor != pa_p_.OptimaStallNetFactor )
        prar.writeField(f_pa_OptimaStallNetFactor, pa_p->OptimaStallNetFactor, _comment, false  );
    if( pa_p->IpmTwinSplit != pa_p_.IpmTwinSplit )
        prar.writeField(f_pa_IpmTwinSplit, pa_p->IpmTwinSplit, _comment, false  );
    if( pa_p->OptimaTwinLabel != pa_p_.OptimaTwinLabel )
        prar.writeField(f_pa_OptimaTwinLabel, pa_p->OptimaTwinLabel, _comment, false  );
    if( pa_p->PhaseSmoothing != pa_p_.PhaseSmoothing )
        prar.writeField(f_pa_PhaseSmoothing, pa_p->PhaseSmoothing, _comment, false  );
    if( pa_p->IpmBalanceStep != pa_p_.IpmBalanceStep )
        prar.writeField(f_pa_IpmBalanceStep, pa_p->IpmBalanceStep, _comment, false  );
    if( pa_p->PsscCleanupBudget != pa_p_.PsscCleanupBudget )
        prar.writeField(f_pa_PsscCleanupBudget, pa_p->PsscCleanupBudget, _comment, false  );
    if( pa_p->DcMinMolecule != pa_p_.DcMinMolecule )
        prar.writeField(f_pa_DcMinMolecule, pa_p->DcMinMolecule, _comment, false  );
    if( pa_p->IpmJumpAhead != pa_p_.IpmJumpAhead )
        prar.writeField(f_pa_IpmJumpAhead, pa_p->IpmJumpAhead, _comment, false  );
    if( pa_p->OptimaJumpAhead != pa_p_.OptimaJumpAhead )
        prar.writeField(f_pa_OptimaJumpAhead, pa_p->OptimaJumpAhead, _comment, false  );
    if( pa_p->TracePolish != pa_p_.TracePolish )
        prar.writeField(f_pa_TracePolish, pa_p->TracePolish, _comment, false  );
    if( pa_p->IpmWarmAbsent != pa_p_.IpmWarmAbsent )
        prar.writeField(f_pa_IpmWarmAbsent, pa_p->IpmWarmAbsent, _comment, false  );
    if( pa_p->IpmFullStep != pa_p_.IpmFullStep )
        prar.writeField(f_pa_IpmFullStep, pa_p->IpmFullStep, _comment, false  );
    if( pa_p->IpmKktCond != pa_p_.IpmKktCond )
        prar.writeField(f_pa_IpmKktCond, pa_p->IpmKktCond, _comment, false  );
    if( pa_p->IpmQrGivens != pa_p_.IpmQrGivens )
        prar.writeField(f_pa_IpmQrGivens, pa_p->IpmQrGivens, _comment, false  );
    if( pa_p->SatTest != pa_p_.SatTest )
        prar.writeField(f_pa_SatTest, pa_p->SatTest, _comment, false  );
    if( pa_p->OptimaCopySwap != pa_p_.OptimaCopySwap )
        prar.writeField(f_pa_OptimaCopySwap, pa_p->OptimaCopySwap, _comment, false  );
    if( pa_p->IpmTwinLabel != pa_p_.IpmTwinLabel )
        prar.writeField(f_pa_IpmTwinLabel, pa_p->IpmTwinLabel, _comment, false  );
    if( pa_p->NoWaterLogO2 != pa_p_.NoWaterLogO2 )
        prar.writeField(f_pa_NoWaterLogO2, pa_p->NoWaterLogO2, _comment, false  );
    if( pa_p->IpmNoProgressNoSS != pa_p_.IpmNoProgressNoSS )
        prar.writeField(f_pa_IpmNoProgressNoSS, pa_p->IpmNoProgressNoSS, _comment, false  );
    if( pa_p->OptimaTpdReseed != pa_p_.OptimaTpdReseed )
        prar.writeField(f_pa_OptimaTpdReseed, pa_p->OptimaTpdReseed, _comment, false  );
    if( pa_p->OptimaExactActivity != pa_p_.OptimaExactActivity )
        prar.writeField(f_pa_OptimaExactActivity, pa_p->OptimaExactActivity, _comment, false  );
    if( pa_p->OptimaHydDissolve != pa_p_.OptimaHydDissolve )
        prar.writeField(f_pa_OptimaHydDissolve, pa_p->OptimaHydDissolve, _comment, false  );
    if( pa_p->OptimaWaterCap != pa_p_.OptimaWaterCap )
        prar.writeField(f_pa_OptimaWaterCap, pa_p->OptimaWaterCap, _comment, false  );
    if( pa_p->OptimaStallWindowWarm != pa_p_.OptimaStallWindowWarm )
        prar.writeField(f_pa_OptimaStallWindowWarm, pa_p->OptimaStallWindowWarm, _comment, false  );
    if( pa_p->OptimaEarlyCapWait != pa_p_.OptimaEarlyCapWait )
        prar.writeField(f_pa_OptimaEarlyCapWait, pa_p->OptimaEarlyCapWait, _comment, false  );
    if( pa_p->OptimaColdTieSeed != pa_p_.OptimaColdTieSeed )
        prar.writeField(f_pa_OptimaColdTieSeed, pa_p->OptimaColdTieSeed, _comment, false  );
    if( pa_p->OptimaFinishPolish != pa_p_.OptimaFinishPolish )
        prar.writeField(f_pa_OptimaFinishPolish, pa_p->OptimaFinishPolish, _comment, false  );
    if( pa_p->NativeFinishTarget != pa_p_.NativeFinishTarget )
        prar.writeField(f_pa_NativeFinishTarget, pa_p->NativeFinishTarget, _comment, false  );
    if( pa_p->OptimaLSSkipHessian != pa_p_.OptimaLSSkipHessian )
        prar.writeField(f_pa_OptimaLSSkipHessian, pa_p->OptimaLSSkipHessian, _comment, false  );
    if( pa_p->OptimaDryTrapFloor != pa_p_.OptimaDryTrapFloor )
        prar.writeField(f_pa_OptimaDryTrapFloor, pa_p->OptimaDryTrapFloor, _comment, false  );
    if( pa_p->IpmBrineDryStart != pa_p_.IpmBrineDryStart )
        prar.writeField(f_pa_IpmBrineDryStart, pa_p->IpmBrineDryStart, _comment, false  );
    if( pa_p->HopLegCap != pa_p_.HopLegCap )
        prar.writeField(f_pa_HopLegCap, pa_p->HopLegCap, _comment, false  );
    if( pa_p->HopAcceptRepair != pa_p_.HopAcceptRepair )
        prar.writeField(f_pa_HopAcceptRepair, pa_p->HopAcceptRepair, _comment, false  );
    if( pa_p->HopNoProgTargets != pa_p_.HopNoProgTargets )
        prar.writeField(f_pa_HopNoProgTargets, pa_p->HopNoProgTargets, _comment, false  );
    if( pa_p->HopPHAgree != pa_p_.HopPHAgree )
        prar.writeField(f_pa_HopPHAgree, pa_p->HopPHAgree, _comment, false  );
    if( pa_p->OptimaPolishGiveUp != pa_p_.OptimaPolishGiveUp )
        prar.writeField(f_pa_OptimaPolishGiveUp, pa_p->OptimaPolishGiveUp, _comment, false  );
    if( pa_p->IpmWarmMbrOptima != pa_p_.IpmWarmMbrOptima )
        prar.writeField(f_pa_IpmWarmMbrOptima, pa_p->IpmWarmMbrOptima, _comment, false  );
    if( pa_p->FixedAmountCheck != pa_p_.FixedAmountCheck )
        prar.writeField(f_pa_FixedAmountCheck, pa_p->FixedAmountCheck, _comment, false  );
    if( pa_p->NativeRescueCap != pa_p_.NativeRescueCap )
        prar.writeField(f_pa_NativeRescueCap, pa_p->NativeRescueCap, _comment, false  );
    if( pa_p->OptimaStallNetFloor != pa_p_.OptimaStallNetFloor )
        prar.writeField(f_pa_OptimaStallNetFloor, pa_p->OptimaStallNetFloor, _comment, false  );
    if( pa_p->OptimaNetDefer != pa_p_.OptimaNetDefer )
        prar.writeField(f_pa_OptimaNetDefer, pa_p->OptimaNetDefer, _comment, false  );
    if( pa_p->OptimaStallReseed != pa_p_.OptimaStallReseed )
        prar.writeField(f_pa_OptimaStallReseed, pa_p->OptimaStallReseed, _comment, false  );
    if( pa_p->OptimaTwinProbe != pa_p_.OptimaTwinProbe )
        prar.writeField(f_pa_OptimaTwinProbe, pa_p->OptimaTwinProbe, _comment, false  );
    if( pa_p->OptimaFinishSkip != pa_p_.OptimaFinishSkip )
        prar.writeField(f_pa_OptimaFinishSkip, pa_p->OptimaFinishSkip, _comment, false  );
    if( pa_p->SitWaterActivity != pa_p_.SitWaterActivity )
        prar.writeField(f_pa_SitWaterActivity, pa_p->SitWaterActivity, _comment, false  );
    if( pa_p->DaviesWaterActivity != pa_p_.DaviesWaterActivity )
        prar.writeField(f_pa_DaviesWaterActivity, pa_p->DaviesWaterActivity, _comment, false  );
    if( pa_p->SitNeutralSelf != pa_p_.SitNeutralSelf )
        prar.writeField(f_pa_SitNeutralSelf, pa_p->SitNeutralSelf, _comment, false  );
    if( pa_p->SitMolalScale != pa_p_.SitMolalScale )
        prar.writeField(f_pa_SitMolalScale, pa_p->SitMolalScale, _comment, false  );
    if( pa_p->SystemWaterMass != pa_p_.SystemWaterMass )
        prar.writeField(f_pa_SystemWaterMass, pa_p->SystemWaterMass, _comment, false  );
    if( pa_p->OptimaTailTraceTpd != pa_p_.OptimaTailTraceTpd )
        prar.writeField(f_pa_OptimaTailTraceTpd, pa_p->OptimaTailTraceTpd, _comment, false  );
    if( pa_p->OptimaDryTrapStall != pa_p_.OptimaDryTrapStall )
        prar.writeField(f_pa_OptimaDryTrapStall, pa_p->OptimaDryTrapStall, _comment, false  );
    if( pa_p->OptimaWaterGuard != pa_p_.OptimaWaterGuard )
        prar.writeField(f_pa_OptimaWaterGuard, pa_p->OptimaWaterGuard, _comment, false  );
    if( pa_p->OptimaLowRankSolve != pa_p_.OptimaLowRankSolve )
        prar.writeField(f_pa_OptimaLowRankSolve, pa_p->OptimaLowRankSolve, _comment, false  );
    if( pa_p->OptimaWaterGuardEarly != pa_p_.OptimaWaterGuardEarly )
        prar.writeField(f_pa_OptimaWaterGuardEarly, pa_p->OptimaWaterGuardEarly, _comment, false  );
    if( pa_p->WarmFloorSeed != pa_p_.WarmFloorSeed )
        prar.writeField(f_pa_WarmFloorSeed, pa_p->WarmFloorSeed, _comment, false  );
    if( pa_p->IpmTraceSolidWeight != pa_p_.IpmTraceSolidWeight )
        prar.writeField(f_pa_IpmTraceSolidWeight, pa_p->IpmTraceSolidWeight, _comment, false  );
    if( pa_p->IpmWaterLost != pa_p_.IpmWaterLost )
        prar.writeField(f_pa_IpmWaterLost, pa_p->IpmWaterLost, _comment, false  );
    if( pa_p->AqActivityPrimal != pa_p_.AqActivityPrimal )
        prar.writeField(f_pa_AqActivityPrimal, pa_p->AqActivityPrimal, _comment, false  );
    if( pa_p->PsscLimitBounds != pa_p_.PsscLimitBounds )
        prar.writeField(f_pa_PsscLimitBounds, pa_p->PsscLimitBounds, _comment, false  );
    if( pa_p->IpmMolalEnergy != pa_p_.IpmMolalEnergy )
        prar.writeField(f_pa_IpmMolalEnergy, pa_p->IpmMolalEnergy, _comment, false  );
    if( pa_p->OptimaIdealExact != pa_p_.OptimaIdealExact )
        prar.writeField(f_pa_OptimaIdealExact, pa_p->OptimaIdealExact, _comment, false  );
    if( pa_p->OptimaSolutionSecant != pa_p_.OptimaSolutionSecant )
        prar.writeField(f_pa_OptimaSolutionSecant, pa_p->OptimaSolutionSecant, _comment, false  );
    if( pa_p->IpmTraceSolidStop != pa_p_.IpmTraceSolidStop )
        prar.writeField(f_pa_IpmTraceSolidStop, pa_p->IpmTraceSolidStop, _comment, false  );
    if( pa_p->OptimaFloorFit != pa_p_.OptimaFloorFit )
        prar.writeField(f_pa_OptimaFloorFit, pa_p->OptimaFloorFit, _comment, false  );
    if( pa_p->OptimaHelperTol != pa_p_.OptimaHelperTol )
        prar.writeField(f_pa_OptimaHelperTol, pa_p->OptimaHelperTol, _comment, false  );
    if( pa_p->OptimaDenseRetry != pa_p_.OptimaDenseRetry )
        prar.writeField(f_pa_OptimaDenseRetry, pa_p->OptimaDenseRetry, _comment, false  );
    if( pa_p->PhaseSmoothingMin != pa_p_.PhaseSmoothingMin )
        prar.writeField(f_pa_PhaseSmoothingMin, pa_p->PhaseSmoothingMin, _comment, false  );
    if( pa_p->AqSmoothingMin != pa_p_.AqSmoothingMin )
        prar.writeField(f_pa_AqSmoothingMin, pa_p->AqSmoothingMin, _comment, false  );
    if( pa_p->OptimaTailRepair != pa_p_.OptimaTailRepair )
        prar.writeField(f_pa_OptimaTailRepair, pa_p->OptimaTailRepair, _comment, false  );
    if( pa_p->PhaseSmoothingNear != pa_p_.PhaseSmoothingNear )
        prar.writeField(f_pa_PhaseSmoothingNear, pa_p->PhaseSmoothingNear, _comment, false  );
    if( pa_p->PhaseSmoothingFlips != pa_p_.PhaseSmoothingFlips )
        prar.writeField(f_pa_PhaseSmoothingFlips, pa_p->PhaseSmoothingFlips, _comment, false  );
    if( pa_p->IpmColdAbsent != pa_p_.IpmColdAbsent )
        prar.writeField(f_pa_IpmColdAbsent, pa_p->IpmColdAbsent, _comment, false  );
    if( pa_p->OptimaWarmFloorPin != pa_p_.OptimaWarmFloorPin )
        prar.writeField(f_pa_OptimaWarmFloorPin, pa_p->OptimaWarmFloorPin, _comment, false  );
    if( pa_p->OptimaLSWarm != pa_p_.OptimaLSWarm )
        prar.writeField(f_pa_OptimaLSWarm, pa_p->OptimaLSWarm, _comment, false  );
    if( pa_p->OptimaKeepMassCheck != pa_p_.OptimaKeepMassCheck )
        prar.writeField(f_pa_OptimaKeepMassCheck, pa_p->OptimaKeepMassCheck, _comment, false  );
    if( pa_p->OptimaWarmFloorPinSteady != pa_p_.OptimaWarmFloorPinSteady )
        prar.writeField(f_pa_OptimaWarmFloorPinSteady, pa_p->OptimaWarmFloorPinSteady, _comment, false  );
    if( pa_p->OptimaRescaleRepair != pa_p_.OptimaRescaleRepair )
        prar.writeField(f_pa_OptimaRescaleRepair, pa_p->OptimaRescaleRepair, _comment, false  );
    if( pa_p->OptimaReuse != pa_p_.OptimaReuse )
        prar.writeField(f_pa_OptimaReuse, pa_p->OptimaReuse, _comment, false  );
    if( pa_p->OptimaSurfaceCap != pa_p_.OptimaSurfaceCap )
        prar.writeField(f_pa_OptimaSurfaceCap, pa_p->OptimaSurfaceCap, _comment, false  );
    if( pa_p->DaviesMolalScale != pa_p_.DaviesMolalScale )
        prar.writeField(f_pa_DaviesMolalScale, pa_p->DaviesMolalScale, _comment, false  );
    if( pa_p->HelgesonPublished != pa_p_.HelgesonPublished )
        prar.writeField(f_pa_HelgesonPublished, pa_p->HelgesonPublished, _comment, false  );
    if( pa_p->LevelCopySplit != pa_p_.LevelCopySplit )
        prar.writeField(f_pa_LevelCopySplit, pa_p->LevelCopySplit, _comment, false  );
    if(!brief_mode || pm.tMin != G_TP_ )
        prar.writeField(f_tMin, pm.tMin, _comment, false  );

    //dynamic arrays
    if( pm.FIs > 0 && pm.Ls > 0 )
    {
        if( _comment )
            prar.writeComment( _comment, "\n## (4) Initial data for multicomponent phases (see DCH file for dimension nPHs)");
        prar.writeArrayF(  f_sMod, pm.sMod[0], pm.FIs, 8L, _comment, brief_mode );

        long int LsModSum;
        long int LsIPxSum;
        long int LsMdcSum;
        long int LsMsnSum;
        long int LsSitSum;
        getLsModsum( LsModSum, LsIPxSum );
        getLsMdcsum( LsMdcSum, LsMsnSum, LsSitSum );

        prar.writeArray(  f_LsMod, pm.LsMod, pm.FIs*3, 3L, _comment, brief_mode);

        if(LsIPxSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# IPxPH: Index lists (in TSolMod convention) for interaction parameters of non-ideal solutions");
            prar.writeArray(  "IPxPH", pm.IPx,  LsIPxSum);
        }
        if(LsModSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# PMc: Tables (in TSolMod convention) of interaction parameter coefficients  for non-ideal solutions");
            prar.writeArray(  "PMc", pm.PMc,  LsModSum);
        }
        prar.writeArray(  f_LsMdc, pm.LsMdc, pm.FIs*3, 3L, _comment, brief_mode);
        if(LsMdcSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# DMc: Tables (in TSolMod convention) of  parameter coefficients for dependent components");
            prar.writeArray(  "DMc", pm.DMc,  LsMdcSum);
        }
        if(LsMsnSum )
        {
            if( _comment )
                prar.writeComment( _comment,  "\n# MoiSN:  end member moiety / site multiplicity number tables (in TSolMod convention) ");
            prar.writeArray(  "MoiSN", pm.MoiSN,  LsMsnSum);
        }
        long int DQFcSum, rcpcSum;
        getLsMdc2sum( DQFcSum, rcpcSum );
        prar.writeArray(  f_LsMdc2, pm.LsMdc2, pm.FIs*3, 3L, _comment, brief_mode);
        if(DQFcSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# DQFc:  Collected array of DQF parameters for DCs in phases ");
            prar.writeArray(  "DQFc", pm.DQFc,  DQFcSum);
        }
        //   if(rcpcSum )
        //   {   if( _comment )
        //          prar.writeComment( _comment, "\n# rcpc:  Collected array of reciprocal parameters for DCs in phases ");
        //     prar.writeArray(  "rcpc", pm.rcpc,  rcpcSum);
        //   }
        long int PhLinSum, lPhcSum;
        getLsPhlsum( PhLinSum,lPhcSum );
        prar.writeArray(  f_LsPhl, pm.LsPhl, pm.FI*2, 2L, _comment, brief_mode);
        if(PhLinSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# PhLin:  indexes of linked phases and link type codes ");
            prar.writeArray(  "PhLin", &pm.PhLin[0][0], PhLinSum*2);
        }
        if(lPhcSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# lPhc:  Collected array of phase link parameters ");
            prar.writeArray(  "lPhc", pm.lPhc,  lPhcSum);
        }
        prar.writeArray(  f_SorMc, pm.SorMc, pm.FIs*16, 16L, _comment, brief_mode);

        // TSorpMod stuff
        long int IsoCtSum, IsoScSum;
        long int IsoPcSum, xSMdSum;
        getLsISmosum( IsoCtSum,IsoScSum,IsoPcSum, xSMdSum );
        prar.writeArray(  f_LsISmo, pm.LsISmo, pm.FIs*4, 4L, _comment, brief_mode);
        if(xSMdSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# xSMd:  denticity of surface species per surface site (site allocation) ");
            prar.writeArray(  "xSMd", pm.xSMd, xSMdSum);
        }
        if(IsoPcSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# IsoPc:  Collected isotherm coefficients per DC ");
            prar.writeArray(  "IsoPc", pm.IsoPc,  IsoPcSum);
        }
        if(IsoScSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# IsoSc:  Collected isotherm coeffs per site");
            prar.writeArray(  "IsoSc", pm.IsoSc, IsoScSum);
        }
        if(IsoCtSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# IsoCt:  Collected isotherm and SATC codes for surface site types");
            prar.writeArray(  "IsoCt", pm.IsoCt,  IsoCtSum, 1L);
        }
        long int EImcSum, mCDcSum;
        getLsESmosum( EImcSum, mCDcSum );
        prar.writeArray(  f_LsESmo, pm.LsESmo, pm.FIs*4, 4L, _comment, brief_mode);
        if(EImcSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# EImc:  Collected EIL model coefficients");
            prar.writeArray(  "EImc", pm.EImc, EImcSum);
        }
        if(mCDcSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# mCDc:  Collected CD EIL model coefficients per DC ");
            prar.writeArray(  "mCDc", pm.mCDc,  mCDcSum);
        }
        // TKinMet stuff
        prar.writeArrayF(  f_kMod, pm.kMod[0], pm.FI, 6L, _comment, brief_mode);
        long int xSKrCSum, ocPRkC_feSArC_Sum;
        long int rpConCSum, apConCSum, AscpCSum;
        getLsKinsum( xSKrCSum, ocPRkC_feSArC_Sum, rpConCSum, apConCSum, AscpCSum );
        prar.writeArray(  f_LsKin, pm.LsKin, pm.FI*6, 6L, _comment, brief_mode);
        if(xSKrCSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# xSKrC:  Collected array of aq/gas/sorption species indexes used in activity products");
            prar.writeArray(  "xSKrC", pm.xSKrC, xSKrCSum);
        }
        if(ocPRkC_feSArC_Sum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# ocPRkC:  Collected array of operation codes for kinetic parallel reaction terms");
            prar.writeArray(  "ocPRkC", &pm.ocPRkC[0][0],  ocPRkC_feSArC_Sum*2);
        }
        if(ocPRkC_feSArC_Sum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# feSArC:  Collected array of fractions of surface area related to parallel reactions");
            prar.writeArray(  "feSArC", pm.feSArC, ocPRkC_feSArC_Sum);
        }
        if(rpConCSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# rpConC:  Collected array of kinetic rate constants");
            prar.writeArray(  "rpConC", pm.rpConC,  rpConCSum);
        }
        if(apConCSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# apConC:  Collected array of parameters per species involved in activity product terms");
            prar.writeArray(  "apConC", pm.apConC, apConCSum);
        }
        if(AscpCSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# AscpC:  parameter coefficients of equation for correction of specific surface area");
            prar.writeArray(  "AscpC", pm.AscpC,  AscpCSum);
        }
        prar.writeArray(  f_PfFact, pm.PfFact, pm.FI, 1L, _comment, brief_mode);

        long int UMpcSum, xICuCSum;
        getLsUptsum( UMpcSum, xICuCSum );
        prar.writeArray(  f_LsUpt, pm.LsUpt, pm.FIs*2, 2L, _comment, brief_mode);
        if( UMpcSum )
        {
            if( _comment )
                prar.writeComment( _comment, "\n# UMpcC:  Collected array of uptake model coefficients");
            prar.writeArray(  "UMpcC", pm.UMpcC, UMpcSum);
        }
        if( pm.xICuC )
        {
            prar.writeArray(  f_xICuC, pm.xICuC, xICuCSum, _comment, brief_mode);
        }

    } // sMod

    if( _comment )
        prar.writeComment( _comment, "\n## (5) Data arrays which are provided neither in DCH nor in DBR files");
    prar.writeArray(  f_B, pm.B,  pm.N, -1L, _comment, brief_mode);

    if( _comment )
        prar.writeComment( _comment, "\n# Initial data for DCs - see DATACH file for dimensions nDC, nDCs");
    prar.writeArray(  f_Pparc, pm.Pparc,  pm.L, -1L, _comment, brief_mode);
    //  ff << "\n\n# This is not necessary - can be calculated from G0 ???????????";
    // prar.writeArray(  "G0", pm.G0,  pm.L);
    prar.writeArray(  f_fDQF, pm.fDQF,  pm.L, -1L, _comment, brief_mode);
    prar.writeArray(  f_lnGmf, pm.lnGmf,  pm.L, -1L, _comment, brief_mode);

    if( _comment )
        prar.writeComment( _comment, "\n# (6) Metastability constraints on DC amounts from above (DUL) and below (DLL)");
    prar.writeArrayF(  f_RLC, pm.RLC, pm.L, 1L, _comment, brief_mode );
    prar.writeArrayF(  f_RSC, pm.RSC, pm.L, 1L, _comment, brief_mode );
    prar.writeArray(  f_DLL, pm.DLL, pm.L, -1L, _comment, brief_mode);
    prar.writeArray(  f_DUL, pm.DUL,  pm.L, -1L, _comment, brief_mode);

    if( _comment )
        prar.writeComment( _comment, "\n# (7) Initial data for Phases\n");
    prar.writeArray(  f_Aalp, pm.Aalp,  pm.FI, -1L, _comment, brief_mode);
    if( PSigm != S_OFF )
    {
        prar.writeArray(  f_Sigw, pm.Sigw,  pm.FI, -1L, _comment, brief_mode);
        prar.writeArray(  f_Sigg, pm.Sigg,  pm.FI, -1L, _comment, brief_mode);
    }
    prar.writeArray(  f_YOF, pm.YOF,  pm.FI, -1L, _comment, brief_mode);

    if( pm.FIat > 0 &&  pm.FIs > 0 )
    { // ADSORPTION AND ION EXCHANGE
        if( _comment )
            prar.writeComment( _comment, "\n# (8) Initial data for sorption phases");

        prar.writeArray(  f_Nfsp, &pm.Nfsp[0][0], pm.FIs*pm.FIat, pm.FIat, _comment, brief_mode);
        prar.writeArray(  f_MASDT, &pm.MASDT[0][0], pm.FIs*pm.FIat, pm.FIat, _comment, brief_mode);
        prar.writeArray(  f_C1, &pm.XcapA[0][0], pm.FIs*pm.FIat, pm.FIat, _comment, brief_mode);
        prar.writeArray(  f_C2, &pm.XcapB[0][0], pm.FIs*pm.FIat, pm.FIat, _comment, brief_mode);
        prar.writeArray(  f_C3, &pm.XcapF[0][0], pm.FIs*pm.FIat, pm.FIat, _comment, brief_mode);
        prar.writeArray(  f_pCh, &pm.Xetaf[0][0], pm.FIs*pm.FIat, pm.FIat, _comment, brief_mode);
        prar.writeArray(  f_SATX, &pm.SATX[0][0], pm.Lads*4, 4L, _comment, brief_mode);
        prar.writeArray(  f_MASDJ, &pm.MASDJ[0][0], pm.Lads*DFCN, (long int)DFCN, _comment, brief_mode);
        prar.writeArrayF(  f_SCM, pm.SCM[0], pm.FIs, pm.FIat, _comment, brief_mode );
        prar.writeArrayF(  f_SACT, pm.SATT, pm.Lads, 1L, _comment, brief_mode );
        prar.writeArrayF(  f_DCads, pm.DCC3, pm.Lads, 1L, _comment, brief_mode );
    }

    //if(!brief_mode || prar.getAlws("dcMod" ))
    prar.writeArrayF(  f_dcMod, pm.dcMod[0], pm.L, 6L, _comment, brief_mode );

    /*
   outArray( ff, "Vol", pm.Vol,  pm.L);
   outArray( ff, "G0", pm.G0,  pm.L);
   outArray( ff, "PUL", pm.PUL,  pm.L);
   outArray( ff, "PLL", pm.PLL,  pm.L);
   outArray( ff, "lnGam", pm.lnGam,  pm.L);
   outArray( ff, "F0", pm.F0,  pm.L);
*/

    if( addMui && !brief_mode )
    {
        prar.writeArray(  f_mui, pm.mui,  pm.N, -1L, _comment, brief_mode);
        prar.writeArray(  f_muk, pm.muk,  pm.FI, -1L, _comment, brief_mode);
        prar.writeArray(  f_muj, pm.muj,  pm.L, -1L, _comment, brief_mode);
    }

    out_format.dump(  _comment );

}

/// Reading structure MULTI (GEM IPM work structure)
template<typename TIO>
void TMultiBase::from_text_file_gemipm( TIO& in_format,  DATACH  *dCH )
{
    BASE_PARAM *pa_p = base_param();
    long int ii, nfild;
    size_t len;

    //static values
    char PAalp;
    char PSigm;

    set_def();
    // every setting starts from its default: a file leaves out the settings at their default values, so a value from a
    // file loaded before into this object must not stay
    {
        char* keepTprn = pa_p->tprn;
        *pa_p = pa_p_;
        pa_p->tprn = keepTprn;
    }
    //mem_set( &pm.N, 0, 39*sizeof(long int));
    //mem_set( &pm.TC, 0, 55*sizeof(double));
    // get sizes from DATACH
    pm.TC = pm.TCc = 25.;
    pm.T = pm.Tc =298.15;
    pm.P = pm.Pc = 1.;
    pm.N = pm.NR = dCH->nIC;
    pm.L = dCH->nDC;
    pm.FI = dCH->nPH;
    pm.FIs = dCH->nPS;
    //
    pm.Ls = 0; //dCH->nDCs;
    for( ii=0; ii<dCH->nPS; ii++)
    {
        pm.Ls += dCH->nDCinPH[ii];
        if( dCH->ccPH[ii] == 'a' )
            pm.LO = pm.Ls-1;
        if( dCH->ccPH[ii] == 'g' || dCH->ccPH[ii] == 'p' || dCH->ccPH[ii] == 'f')
            pm.PG = dCH->nDCinPH[ii];
    }

    // setup default constants
    base_param()->PE = 1;
    pm.E = 1;
    pm.PV = 0;
    pm.PSOL = 0;
    PAalp = '+';
    PSigm = '+';
    pm.Lads = 0;
    pm.FIa = 0;
    pm.FIat = 0; //6
    pm.PLIM  = 1;

    // static arrays
    io_formats::TReadArrays<TIO> rdar( 8, MULTI_static_fields, in_format);
    if( !in_format.skip_line() ) // Skip line without <ID_key> in old format
    {
      rdar.readNext( "ID_key");
      rdar.readArray( "ID_key", pm.stkey,  1, EQ_RKLEN);
    }

    nfild = rdar.findNext();
    while( nfild >=0 )
    {
        switch( nfild )
        {
        case f_pa_PE: rdar.readArray("pa_PE" , &pa_p->PE, 1);
            pm.E = pa_p->PE;
            break;
        case f_PV: rdar.readArray("PV" , &pm.PV, 1);
            break;
        case f_PSOL: rdar.readArray("PSOL" , &pm.PSOL, 1);
            break;
        case f_PAalp: rdar.readArray("PAalp" , &PAalp, 1, 1);
            break;
        case f_PSigm: rdar.readArray("PSigm" , &PSigm, 1, 1);
            break;
        case f_Lads: rdar.readArray("Lads" , &pm.Lads, 1);
            break;
        case f_FIa: rdar.readArray("FIa" , &pm.FIa, 1);
            break;
        case f_FIat: rdar.readArray("FIat" , &pm.FIat, 1);
            break;
        }
        nfild = rdar.findNext();
    }

    // testing read
    std::string ret = rdar.testRead();
    if( !ret.empty() )
    { ret += " - fields must be read from the MULTI structure";
        Error( "Reading project file", ret );
    }

    // Try fix error 09.12.2025 lost pm.E after reading gems3k files
    if( pm.E && dCH->ccIC[dCH->nICb-1] != IC_CHARGE) {
        pm.E = 0;
    }

    PAalp_ = PAalp;
    PSigm_ = PSigm;
    multi_realloc( PAalp, PSigm );

    // get dynamic data from DATACH file
    for( ii=0; ii<dCH->nPH; ii++)
        pm.L1[ii] = dCH->nDCinPH[ii];

    for( ii=0; ii<dCH->nIC*dCH->nDC; ii++)
        pm.A[ii] = dCH->A[ii];

    if( pm.EZ )
    { long int iZ=-1;
        for(  ii=0; ii<dCH->nDC; ii++ )
            if( dCH->ccIC[ii] == IC_CHARGE )
                break;
        if( ii< dCH->nDC )
        { iZ = ii;
            for( ii=0; ii<dCH->nDC; ii++)
                pm.EZ[ii] = pm.A[pm.N*ii+iZ];
        }
    }

    for( ii=0; ii< dCH->nIC; ii++ )
    {
        pm.Awt[ii]  = dCH->ICmm[ii]*1e3;
        fillValue(pm.SB[ii], ' ', MAXICNAME );
        len = dCH->ICNL[ii].length();
        copyValues(pm.SB[ii], dCH->ICNL[ii], std::min<size_t>(len,MAXICNAME));
        pm.SB[ii][MAXICNAME] = dCH->ccIC[ii];
        pm.ICC[ii] =  dCH->ccIC[ii];
    }

    if( std::fabs(dCH->DCmm[0]) < 1e-32 )  // Restore DCmm if skipped from the DCH file
        for( long int jj=0; jj< dCH->nDC; jj++ )  // Added by DK on 03.03.2007
        {
            dCH->DCmm[jj] = 0.0;
            for( ii=0; ii< dCH->nIC; ii++ )
                dCH->DCmm[jj] += dCH->ICmm[ii]*dCH->A[jj*dCH->nIC+ii];
        }

    for( ii=0; ii< dCH->nDC; ii++ )
    {
        pm.MM[ii] = dCH->DCmm[ii]*1e3;
        pm.DCC[ii] = dCH->ccDC[ii];
        len = dCH->DCNL[ii].length();
        copyValues(pm.SM[ii], dCH->DCNL[ii], std::min<size_t>(len,MAXDCNAME) );
    }

    for( ii=0; ii< dCH->nPH; ii++ )
    {
        len = dCH->PHNL[ii].length();
        fillValue( pm.SF[ii], ' ', MAXPHNAME+MAXSYMB );
        copyValues( pm.SF[ii]+MAXSYMB, dCH->PHNL[ii], std::min<size_t>(len,MAXPHNAME) );
        pm.SF[ii][0] = dCH->ccPH[ii];
        pm.PHC[ii] = dCH->ccPH[ii];
    }

    // !!!!  copyValues( pm.DCCW, dCH->ccDCW, dCH->nDC);
    // set up DCCW
    ConvertDCC();

    //dynamic data
    io_formats::TReadArrays<TIO>   rddar( 243, MULTI_dynamic_fields, in_format);

    // set up array flags for permanent fields

    if( !( pm.FIs > 0 && pm.Ls > 0 ) )
    {
        rddar.setNoAlws( (long int)(f_sMod ));
        rddar.setNoAlws( f_LsMod );
        rddar.setNoAlws( f_LsMdc );
    }
    if( PSigm == S_OFF )
    {
        rddar.setNoAlws( f_Sigw );
        rddar.setNoAlws( f_Sigg );
    }
    if( !( pm.FIat > 0 &&  pm.FIs > 0 ) )
    { /* ADSORPTION AND ION EXCHANGE */
        rddar.setNoAlws( f_Nfsp );
        rddar.setNoAlws( f_MASDT );
        rddar.setNoAlws( f_C1 );
        rddar.setNoAlws( f_C2 );
        rddar.setNoAlws( f_C3 );
        rddar.setNoAlws( f_pCh );
        rddar.setNoAlws( f_SATX );
        rddar.setNoAlws( f_MASDJ );
        rddar.setNoAlws( f_SCM );
        rddar.setNoAlws( f_SACT );
        rddar.setNoAlws( f_DCads );
    }

    // Read dynamic arrays
    nfild = rddar.findNext();
    while( nfild >=0 )
    {
        switch( nfild )
        { case f_sMod: if( !pm.sMod )
                Error( "Reading IPM file", "Array sMod is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "sMod" , pm.sMod[0], pm.FIs, 8 );
            break;
        case f_LsMod:{ if( !pm.LsMod )
                Error( "Reading IPM file", "Array LsMod is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "LsMod" , pm.LsMod, pm.FIs*3) ;
            long int LsModSum;
            long int LsIPxSum;
            getLsModsum( LsModSum, LsIPxSum );
            if(LsIPxSum )
            {
                rddar.readNext( "IPxPH");
                alloc_IPx(LsIPxSum);
                rddar.readArray( "IPxPH", pm.IPx,  LsIPxSum);
            }
            if(LsModSum )
            {
                rddar.readNext( "PMc");
                alloc_PMc(LsModSum);
                rddar.readArray( "PMc", pm.PMc,  LsModSum);
            }
            break;
        }
        case f_LsMdc: { if( !pm.LsMdc )
                Error( "Reading IPM file", "Array LsMdc is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "LsMdc" , pm.LsMdc, pm.FIs*3 );
            long int LsMdcSum;
            long int LsMsnSum;
            long int LsSitSum;
            getLsMdcsum( LsMdcSum,LsMsnSum, LsSitSum );
            if(LsMdcSum )
            {
                rddar.readNext( "DMc");
                alloc_DMc(LsMdcSum);
                rddar.readArray( "DMc", pm.DMc,  LsMdcSum);
            }
            if(LsMsnSum )
            {
                rddar.readNext( "MoiSN");
                alloc_MoiSN(LsMsnSum);
                alloc_SitFr(LsSitSum);
                fillValue( pm.SitFr, 0., LsSitSum );
                rddar.readArray( "MoiSN", pm.MoiSN,  LsMsnSum);
                // ??? rddar.readArray( "SitFr", pm.SitFr,  LsSitSum);
            }
            break;
        }
        case f_LsMdc2:
        {
            if( !pm.LsMdc2 )
                Error( "Reading IPM file", "Array LsMdc2 is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray(  "LsMdc2", pm.LsMdc2, pm.FIs*3);
            long int DQFcSum, rcpcSum;
            getLsMdc2sum( DQFcSum, rcpcSum );
            if(DQFcSum )
            {
                rddar.readNext( "DQFc");
                alloc_DQFc(DQFcSum);
                rddar.readArray(  "DQFc", pm.DQFc,  DQFcSum);
            }
            break;
        }
        case f_LsPhl:
        { if( !pm.LsPhl )
                Error( "Reading IPM file", "Array LsPhl is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray(  "LsPhl",  pm.LsPhl, pm.FI*2);
            long int PhLinSum, lPhcSum;
            getLsPhlsum( PhLinSum,lPhcSum );

            if(PhLinSum )
            {
                rddar.readNext( "PhLin");
                alloc_PhLin(PhLinSum);
                rddar.readArray(  "PhLin", &pm.PhLin[0][0], PhLinSum*2);
            }
            if(lPhcSum )
            {
                rddar.readNext( "lPhc");
                alloc_lPhc(lPhcSum);
                rddar.readArray(  "lPhc", pm.lPhc,  lPhcSum);
            }
            break;
        }
        case f_SorMc:
            rddar.readArray(  "SorMc", pm.SorMc, pm.FIs*16);
            break;
            // TSorpMod stuff
        case f_LsISmo:
        { if( !pm.LsISmo )
                Error( "Reading IPM file", "Array LsISmo is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray(  "LsISmo",  pm.LsISmo, pm.FIs*4);

            long int IsoCtSum, IsoScSum;
            long int IsoPcSum, xSMdSum;
            getLsISmosum( IsoCtSum,IsoScSum,IsoPcSum, xSMdSum );

            if(xSMdSum )
            {
                rddar.readNext( "xSMd");
                alloc_xSMd(xSMdSum);
                rddar.readArray(  "xSMd", pm.xSMd, xSMdSum);
            }
            if(IsoPcSum )
            {
                rddar.readNext( "IsoPc");
                alloc_IsoPc(IsoPcSum);
                rddar.readArray(  "IsoPc", pm.IsoPc,  IsoPcSum);
            }
            if(IsoScSum )
            {
                rddar.readNext( "IsoSc");
                alloc_IsoSc(IsoScSum);
                rddar.readArray(  "IsoSc", pm.IsoSc, IsoScSum);
            }
            if(IsoCtSum )
            {
                rddar.readNext( "IsoCt");
                alloc_IsoCt(IsoCtSum);
                rddar.readArray(  "IsoCt", pm.IsoCt,  IsoCtSum, 1L);
            }
            break;
        }
        case f_LsESmo:
        {
            if( !pm.LsESmo )
                Error( "Reading IPM file", "Array LsESmo is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray(  "LsESmo",  pm.LsESmo, pm.FIs*4);
            long int EImcSum, mCDcSum;
            getLsESmosum( EImcSum, mCDcSum );

            if(EImcSum )
            {
                rddar.readNext( "EImc");
                alloc_EImc(EImcSum);
                rddar.readArray(  "EImc", pm.EImc, EImcSum);
            }
            if(mCDcSum )
            {
                rddar.readNext( "mCDc");
                alloc_mCDc( mCDcSum );
                rddar.readArray(  "mCDc", pm.mCDc,  mCDcSum);
            }
            break;
        }
            // TKinMet stuff
        case f_kMod:
            rddar.readArray(  "kMod", pm.kMod[0], pm.FI, 6L);
            break;
        case f_LsKin:
        {
            if( !pm.LsKin )
                Error( "Reading IPM file", "Array LsKin is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray(  "LsKin",  pm.LsKin, pm.FI*6);

            long int xSKrCSum, ocPRkC_feSArC_Sum;
            long int rpConCSum, apConCSum, AscpCSum;
            getLsKinsum( xSKrCSum, ocPRkC_feSArC_Sum, rpConCSum, apConCSum, AscpCSum );
            if(xSKrCSum )
            {
                rddar.readNext( "xSKrC");
                alloc_xSKrC(xSKrCSum);
                rddar.readArray(  "xSKrC", pm.xSKrC, xSKrCSum);
            }
            if(ocPRkC_feSArC_Sum )
            {
                rddar.readNext( "ocPRkC");
                alloc_ocPRkC(ocPRkC_feSArC_Sum);
                alloc_feSArC(ocPRkC_feSArC_Sum);
                rddar.readArray(  "ocPRkC", &pm.ocPRkC[0][0],  ocPRkC_feSArC_Sum*2);
                rddar.readNext( "feSArC");
                rddar.readArray(  "feSArC", pm.feSArC, ocPRkC_feSArC_Sum);
            }
            if(rpConCSum )
            {
                rddar.readNext( "rpConC");
                alloc_rpConC(rpConCSum);
                rddar.readArray(  "rpConC", pm.rpConC,  rpConCSum);
            }
            if(apConCSum )
            {
                rddar.readNext( "apConC");
                alloc_apConC(apConCSum);
                rddar.readArray(  "apConC", pm.apConC, apConCSum);
            }
            if(AscpCSum )
            {
                rddar.readNext( "AscpC");
                alloc_AscpC(AscpCSum);
                rddar.readArray(  "AscpC", pm.AscpC,  AscpCSum);
            }
            break;
        }
        case f_LsUpt:
        {
            if( !pm.LsUpt )
                Error( "Reading IPM file", "Array LsUpt is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray(  "LsUpt",  pm.LsUpt, pm.FIs*2);

            long int UMpcSum, xICuCSum;
            getLsUptsum( UMpcSum, xICuCSum );
            if(UMpcSum )
            {
                rddar.readNext( "UMpcC");
                alloc_UMpcC(UMpcSum);
                rddar.readArray(  "UMpcC", pm.UMpcC, UMpcSum);
            }
            break;
        }
        case f_PfFact:  rddar.readArray(  "PfFact", pm.PfFact, pm.FI );
            break;
        case f_xICuC:
        {
            long int UMpcSum, xICuCSum;
            getLsUptsum( UMpcSum, xICuCSum );
            alloc_xICuC(xICuCSum);
            rddar.readArray(  "xICuC", pm.xICuC, xICuCSum );
            break;
        }
        case f_B: rddar.readArray( "B", pm.B,  pm.N);
            break;
        case f_DCCW: rddar.readArray( "DCCW", pm.DCCW,  pm.L, 1);
            break;
        case f_Pparc: rddar.readArray( "Pparc", pm.Pparc,  pm.L);
            break;
        case f_fDQF: rddar.readArray( "fDQF", pm.fDQF,  pm.L);
            break;
        case f_lnGmf: rddar.readArray( "lnGmf", pm.lnGmf,  pm.L);
            break;
        case f_RLC: rddar.readArray( "RLC", pm.RLC, pm.L, 1 );
            break;
        case f_RSC: rddar.readArray( "RSC", pm.RSC, pm.L, 1 );
            break;
        case f_DLL: rddar.readArray( "DLL", pm.DLL,  pm.L);
            break;
        case f_DUL: rddar.readArray( "DUL", pm.DUL,  pm.L);
            break;
        case f_Aalp: rddar.readArray( "Aalp", pm.Aalp,  pm.FI);
            break;
        case f_Sigw: if( !pm.Sigw )
                Error( "Reading IPM file", "Array Sigw is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "Sigw", pm.Sigw,  pm.FI);
            break;
        case f_Sigg: if( !pm.Sigg )
                Error( "Reading IPM file", "Array Sigg is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "Sigg", pm.Sigg,  pm.FI);
            break;
        case f_YOF: rddar.readArray( "YOF", pm.YOF,  pm.FI);
            break;
        case f_Nfsp: if( !pm.Nfsp )
                Error( "Reading IPM file", "Array Nfsp is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "Nfsp", &pm.Nfsp[0][0], pm.FIs*pm.FIat);
            break;
        case f_MASDT: if( !pm.MASDT )
                Error( "Reading IPM file", "Array MASDT is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "MASDT", &pm.MASDT[0][0], pm.FIs*pm.FIat);
            break;
        case f_C1: if( !pm.XcapA )
                Error( "Reading IPM file", "Array C1 is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "C1", &pm.XcapA[0][0], pm.FIs*pm.FIat);
            break;
        case f_C2: if( !pm.XcapB )
                Error( "Reading IPM file", "Array C2 is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "C2", &pm.XcapB[0][0], pm.FIs*pm.FIat);
            break;
        case f_C3: if( !pm.XcapF )
                Error( "Reading IPM file", "Array C3 is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "C3", &pm.XcapF[0][0], pm.FIs*pm.FIat);
            break;
        case f_pCh: if( !pm.Xetaf )
                Error( "Reading IPM file", "Array pCh is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "pCh", &pm.Xetaf[0][0], pm.FIs*pm.FIat);
            break;
        case f_SATX: if( !pm.SATX )
                Error( "Reading IPM file", "Array SATX is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "SATX", &pm.SATX[0][0], pm.Lads*4);
            break;
        case f_MASDJ: if( !pm.MASDJ )
                Error( "Reading IPM file", "Array MASDJ is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "MASDJ", &pm.MASDJ[0][0], pm.Lads*DFCN);
            break;
        case f_SCM: if( !pm.SCM )
                Error( "Reading IPM file", "Array SCM is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "SCM", pm.SCM[0], pm.FIs, pm.FIat );
            break;
        case f_SACT: if( !pm.SATT )
                Error( "Reading IPM file", "Array SACT is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "SACT", pm.SATT, pm.Lads, 1 );
            break;
        case f_DCads: if( !pm.DCC3 )
                Error( "Reading IPM file", "Array DCads is in the file but this problem does not use it (the dimension header says so). Try: remove the field, or re-export the project from GEMS.");
            rddar.readArray( "DCads", pm.DCC3, pm.Lads, 1 );
            break;
        case f_pa_DB: rddar.readArray( "pa_DB" , &pa_p->DB, 1);
            break;
        case f_pa_DHB: rddar.readArray("pa_DHB", &pa_p->DHB, 1);
            break;
        case f_pa_EPS: rddar.readArray("pa_EPS" , &pa_p->EPS, 1);
            break;
        case f_pa_DK: rddar.readArray("pa_DK" , &pa_p->DK, 1);
            break;
        case f_pa_DF: rddar.readArray("pa_DF" , &pa_p->DF, 1);
            break;
        case f_pa_DP: {   // stored as short: a larger value would wrap round silently
            long int v = pa_p->DP;
            rddar.readArray("pa_DP", &v, 1);
            if( v > 32767 || v < 1 )
                ipm_logger->warn( "pa_DP = {} is outside 1..32767; using {}.", v, v > 32767 ? 32767 : pa_p->DP );
            if( v > 32767 ) v = 32767;
            if( v >= 1 ) pa_p->DP = static_cast<short>( v );
            break;
        }
        case f_pa_IIM: {   // stored as short: a larger value would wrap round silently
            long int v = pa_p->IIM;
            rddar.readArray("pa_IIM", &v, 1);
            if( v > 32767 || v < 1 )
                ipm_logger->warn( "pa_IIM = {} is outside 1..32767; using {}.", v, v > 32767 ? 32767 : pa_p->IIM );
            if( v > 32767 ) v = 32767;
            if( v >= 1 ) pa_p->IIM = static_cast<short>( v );
            break;
        }
        case f_pa_PD: rddar.readArray("pa_PD" , &pa_p->PD, 1);
            break;
        case f_pa_PRD: rddar.readArray("pa_PRD" , &pa_p->PRD, 1);
            break;
        case f_pa_AG: rddar.readArray("pa_AG" , &pa_p->AG, 1);
            break;
        case f_pa_DGC: rddar.readArray("pa_DGC" , &pa_p->DGC, 1);
            break;
        case f_pa_PSM: rddar.readArray("pa_PSM" , &pa_p->PSM, 1);
            break;
        case f_pa_GAR: rddar.readArray("pa_GAR" , &pa_p->GAR, 1);
            break;
        case f_pa_GAH: rddar.readArray("pa_GAH" , &pa_p->GAH, 1);
            break;
        case f_pa_DS: rddar.readArray("pa_DS", &pa_p->DS, 1);
            break;
        case f_pa_XwMin: rddar.readArray("pa_XwMin" , &pa_p->XwMin, 1);
            break;
        case f_pa_ScMin: rddar.readArray("pa_ScMin" , &pa_p->ScMin, 1);
            break;
        case f_pa_DcMin: rddar.readArray("pa_DcMin" , &pa_p->DcMin, 1);
            break;
        case f_pa_PhMin: rddar.readArray("pa_PhMin" , &pa_p->PhMin, 1);
            break;
        case f_pa_ICmin: rddar.readArray("pa_ICmin" , &pa_p->ICmin, 1);
            break;
        case f_pa_PC: rddar.readArray("pa_PC" , &pa_p->PC, 1);
            break;
        case f_pa_DFM: rddar.readArray("pa_DFM" , &pa_p->DFM, 1);
            break;
        case f_pa_DFYw: rddar.readArray("pa_DFYw" , &pa_p->DFYw, 1);
            break;
        case f_pa_DFYaq: rddar.readArray("pa_DFYaq" , &pa_p->DFYaq, 1);
            break;
        case f_pa_DFYid: rddar.readArray("pa_DFYid" , &pa_p->DFYid, 1);
            break;
        case f_pa_DFYr: rddar.readArray("pa_DFYr" , &pa_p->DFYr, 1);
            break;
        case f_pa_DFYh: rddar.readArray("pa_DFYh" , &pa_p->DFYh, 1);
            break;
        case f_pa_DFYc: rddar.readArray("pa_DFYc" , &pa_p->DFYc, 1);
            break;
        case f_pa_DFYs: rddar.readArray("pa_DFYs", &pa_p->DFYs, 1);
            break;
        case f_pa_DW: rddar.readArray("pa_DW", &pa_p->DW , 1);
            break;
        case f_pa_DT: rddar.readArray("pa_DT", &pa_p->DT , 1);
            break;
        case f_pa_GAS: rddar.readArray("pa_GAS", &pa_p->GAS, 1);
            break;
        case f_pa_DG: rddar.readArray("pa_DG" , &pa_p->DG, 1);
            break;
        case f_pa_DNS: rddar.readArray("pa_DNS" , &pa_p->DNS, 1);
            break;
        case f_pa_IEPS: rddar.readArray("pa_IEPS" , &pa_p->IEPS, 1);
            break;
        case f_pKin: rddar.readArray("pKin" , &pm.PLIM, 1);
            break;
        case f_pa_DKIN: rddar.readArray("pa_DKIN" , &pa_p->DKIN, 1);
            break;
        case f_mui: rddar.readArray("mui" , pm.mui, pm.N);
            break;
        case f_muk: rddar.readArray("muk" , pm.muk, pm.FI);
            break;
        case f_muj: rddar.readArray("muj" , pm.muj, pm.L);
            break;
        case f_pa_PLLG: rddar.readArray("pa_PLLG" , &pa_p->PLLG, 1);
            break;
        case f_pa_PSTALL: rddar.readArray("pa_PSTALL" , &pa_p->PSTALL, 1);
            break;
        case f_pa_OptimaTol: rddar.readArray("pa_OptimaTol" , &pa_p->OptimaTol, 1);
            break;
        case f_pa_LogBarrierTau: rddar.readArray("pa_LogBarrierTau" , &pa_p->LogBarrierTau, 1);
            break;
        case f_pa_OptimaMaxStepRatio: rddar.readArray("pa_OptimaMaxStepRatio" , &pa_p->OptimaMaxStepRatio, 1);
            break;
        case f_pa_PhaseHessianFloor: rddar.readArray("pa_PhaseHessianFloor" , &pa_p->PhaseHessianFloor, 1);
            break;
        case f_pa_OptimaStallWindow: rddar.readArray("pa_OptimaStallWindow" , &pa_p->OptimaStallWindow, 1);
                break;
        case f_pa_OptimaMaxSeconds: rddar.readArray("pa_OptimaMaxSeconds" , &pa_p->OptimaMaxSeconds, 1);
                break;
        case f_pa_OptimaFDHessian: rddar.readArray("pa_OptimaFDHessian" , &pa_p->OptimaFDHessian, 1);
                break;
        case f_pa_OptimaMoleFracHessian: rddar.readArray("pa_OptimaMoleFracHessian" , &pa_p->OptimaMoleFracHessian, 1);
                break;
        case f_pa_OptimaPhaseCompaction: rddar.readArray("pa_OptimaPhaseCompaction" , &pa_p->OptimaPhaseCompaction, 1);
                break;
        case f_pa_OptimaFDHessianDelay: rddar.readArray("pa_OptimaFDHessianDelay" , &pa_p->OptimaFDHessianDelay, 1);
                break;
        case f_pa_OptimaDcFloor: rddar.readArray("pa_OptimaDcFloor" , &pa_p->OptimaDcFloor, 1);
                break;
        case f_pa_MbClassRule: rddar.readArray("pa_MbClassRule" , &pa_p->MbClassRule, 1);
                break;
        case f_pa_OptimaEarlyStabilityAt: rddar.readArray("pa_OptimaEarlyStabilityAt" , &pa_p->OptimaEarlyStabilityAt, 1);
                break;
        case f_pa_OptimaDimReduceTol: rddar.readArray("pa_OptimaDimReduceTol" , &pa_p->OptimaDimReduceTol, 1);
                    break;
        case f_pa_OptimaZeroAbsent: rddar.readArray("pa_OptimaZeroAbsent" , &pa_p->OptimaZeroAbsent, 1);
                break;
        case f_pa_OptimaReadmitSeed: rddar.readArray("pa_OptimaReadmitSeed" , &pa_p->OptimaReadmitSeed, 1);
                break;
        case f_pa_IpmStallWindow: rddar.readArray("pa_IpmStallWindow" , &pa_p->IpmStallWindow, 1);
                break;
        case f_pa_MbReproject: rddar.readArray("pa_MbReproject" , &pa_p->MbReproject, 1);
                break;
        case f_pa_DeterminacyWarn: rddar.readArray("pa_DeterminacyWarn" , &pa_p->DeterminacyWarn, 1);
                break;
        case f_pa_ColdRetryNudges: rddar.readArray("pa_ColdRetryNudges" , &pa_p->ColdRetryNudges, 1);
                break;
        case f_pa_OptimaPreSolveFirstIters: rddar.readArray("pa_OptimaPreSolveFirstIters" , &pa_p->OptimaPreSolveFirstIters, 1);
                break;
        case f_pa_LpDualFillout: rddar.readArray("pa_LpDualFillout" , &pa_p->LpDualFillout, 1);
            break;
        case f_pa_FilloutBudget: rddar.readArray("pa_FilloutBudget" , &pa_p->FilloutBudget, 1);
            break;
        case f_pa_StabTPD: rddar.readArray("pa_StabTPD" , &pa_p->StabTPD, 1);
            break;
        case f_pa_IpmAugmentedKKT: rddar.readArray("pa_IpmAugmentedKKT" , &pa_p->IpmAugmentedKKT, 1);
            break;
        case f_pa_IpmLoopTweaks: rddar.readArray("pa_IpmLoopTweaks" , &pa_p->IpmLoopTweaks, 1);
            break;
        case f_pa_OptimaLineSearch: rddar.readArray("pa_OptimaLineSearch" , &pa_p->OptimaLineSearch, 1);
            break;
        case f_pa_OptimaFDDiagFloor: rddar.readArray("pa_OptimaFDDiagFloor" , &pa_p->OptimaFDDiagFloor, 1);
            break;
        case f_pa_OptimaLSStallEscape: rddar.readArray("pa_OptimaLSStallEscape" , &pa_p->OptimaLSStallEscape, 1);
            break;
        case f_pa_OptimaLSWindow: rddar.readArray("pa_OptimaLSWindow" , &pa_p->OptimaLSWindow, 1);
            break;
        case f_pa_OptimaLSRejectWorse: rddar.readArray("pa_OptimaLSRejectWorse" , &pa_p->OptimaLSRejectWorse, 1);
            break;
        case f_pa_OptimaTpdAccept: rddar.readArray("pa_OptimaTpdAccept" , &pa_p->OptimaTpdAccept, 1);
            break;
        case f_pa_OptimaCgSeed: rddar.readArray("pa_OptimaCgSeed" , &pa_p->OptimaCgSeed, 1);
            break;
        case f_pa_OptimaColdRetry: rddar.readArray("pa_OptimaColdRetry" , &pa_p->OptimaColdRetry, 1);
            break;
        case f_pa_OptimaFinish: rddar.readArray("pa_OptimaFinish" , &pa_p->OptimaFinish, 1);
            break;
        case f_pa_OptimaAcceptRepair: rddar.readArray("pa_OptimaAcceptRepair" , &pa_p->OptimaAcceptRepair, 1);
            break;
        case f_pa_NativeOptimaFinish: rddar.readArray("pa_NativeOptimaFinish" , &pa_p->NativeOptimaFinish, 1);
            break;
        case f_pa_OptimaCollapseCheck: rddar.readArray("pa_OptimaCollapseCheck" , &pa_p->OptimaCollapseCheck, 1);
            break;
        case f_pa_OptimaFastFirst: rddar.readArray("pa_OptimaFastFirst" , &pa_p->OptimaFastFirst, 1);
            break;
        case f_pa_OptimaFloorCurvature: rddar.readArray("pa_OptimaFloorCurvature" , &pa_p->OptimaFloorCurvature, 1);
            break;
        case f_pa_OptimaEmptySolvent: rddar.readArray("pa_OptimaEmptySolvent" , &pa_p->OptimaEmptySolvent, 1);
            break;
        case f_pa_OptimaTpdVeto: rddar.readArray("pa_OptimaTpdVeto" , &pa_p->OptimaTpdVeto, 1);
            break;
        case f_pa_OptimaEmptyPreSolveSkip: rddar.readArray("pa_OptimaEmptyPreSolveSkip" , &pa_p->OptimaEmptyPreSolveSkip, 1);
            break;
        case f_pa_OptimaTwinReadmit: rddar.readArray("pa_OptimaTwinReadmit" , &pa_p->OptimaTwinReadmit, 1);
            break;
        case f_pa_OptimaDryRetry: rddar.readArray("pa_OptimaDryRetry" , &pa_p->OptimaDryRetry, 1);
            break;
        case f_pa_OptimaCallCap: rddar.readArray("pa_OptimaCallCap" , &pa_p->OptimaCallCap, 1);
            break;
        case f_pa_OptimaCapNudges: rddar.readArray("pa_OptimaCapNudges" , &pa_p->OptimaCapNudges, 1);
            break;
        case f_pa_OptimaFinishFirst: rddar.readArray("pa_OptimaFinishFirst" , &pa_p->OptimaFinishFirst, 1);
            break;
        case f_pa_OptimaFastFrozen: rddar.readArray("pa_OptimaFastFrozen" , &pa_p->OptimaFastFrozen, 1);
            break;
        case f_pa_OptimaFastDiverge: rddar.readArray("pa_OptimaFastDiverge" , &pa_p->OptimaFastDiverge, 1);
            break;
        case f_pa_OptimaRedoxFree: rddar.readArray("pa_OptimaRedoxFree" , &pa_p->OptimaRedoxFree, 1);
            break;
        case f_pa_OptimaFastRises: rddar.readArray("pa_OptimaFastRises" , &pa_p->OptimaFastRises, 1);
            break;
        case f_pa_OptimaPreSolveSeed: rddar.readArray("pa_OptimaPreSolveSeed" , &pa_p->OptimaPreSolveSeed, 1);
            break;
        case f_pa_OptimaColdLevel: rddar.readArray("pa_OptimaColdLevel" , &pa_p->OptimaColdLevel, 1);
            break;
        case f_pa_OptimaLevelStart: rddar.readArray("pa_OptimaLevelStart" , &pa_p->OptimaLevelStart, 1);
            break;
        case f_pa_OptimaFastCollapse: rddar.readArray("pa_OptimaFastCollapse" , &pa_p->OptimaFastCollapse, 1);
            break;
        case f_pa_OptimaFrozenCut: rddar.readArray("pa_OptimaFrozenCut" , &pa_p->OptimaFrozenCut, 1);
            break;
        case f_pa_OptimaDryOut: rddar.readArray("pa_OptimaDryOut" , &pa_p->OptimaDryOut, 1);
            break;
        case f_pa_OptimaTailStop: rddar.readArray("pa_OptimaTailStop" , &pa_p->OptimaTailStop, 1);
            break;
        case f_pa_OptimaTailStopWarm: rddar.readArray("pa_OptimaTailStopWarm" , &pa_p->OptimaTailStopWarm, 1);
            break;
        case f_pa_OptimaTailDryOnly: rddar.readArray("pa_OptimaTailDryOnly" , &pa_p->OptimaTailDryOnly, 1);
            break;
        case f_pa_OptimaWaterKeep: rddar.readArray("pa_OptimaWaterKeep" , &pa_p->OptimaWaterKeep, 1);
            break;
        case f_pa_OptimaSnapLeaving: rddar.readArray("pa_OptimaSnapLeaving" , &pa_p->OptimaSnapLeaving, 1);
            break;
        case f_pa_OptimaPartialPivLU: rddar.readArray("pa_OptimaPartialPivLU" , &pa_p->OptimaPartialPivLU, 1);
            break;
        case f_pa_IpmQrSortPivot: rddar.readArray("pa_IpmQrSortPivot" , &pa_p->IpmQrSortPivot, 1);
            break;
        case f_pa_OptimaLSWarmTrials: rddar.readArray("pa_OptimaLSWarmTrials" , &pa_p->OptimaLSWarmTrials, 1);
            break;
        case f_pa_TpdStrongBasins: rddar.readArray("pa_TpdStrongBasins" , &pa_p->TpdStrongBasins, 1);
            break;
        case f_pa_IpmLevelStart: rddar.readArray("pa_IpmLevelStart" , &pa_p->IpmLevelStart, 1);
            break;
        case f_pa_OptimaFastAcceptCut: rddar.readArray("pa_OptimaFastAcceptCut" , &pa_p->OptimaFastAcceptCut, 1);
            break;
        case f_pa_OptimaLevelFinish: rddar.readArray("pa_OptimaLevelFinish" , &pa_p->OptimaLevelFinish, 1);
            break;
        case f_pa_IpmNoProgress: rddar.readArray("pa_IpmNoProgress" , &pa_p->IpmNoProgress, 1);
            break;
        case f_pa_OptimaFDPureSkip: rddar.readArray("pa_OptimaFDPureSkip" , &pa_p->OptimaFDPureSkip, 1);
            break;
        case f_pa_OptimaFinishStall: rddar.readArray("pa_OptimaFinishStall" , &pa_p->OptimaFinishStall, 1);
            break;
        case f_pa_OptimaTraceRespread: rddar.readArray("pa_OptimaTraceRespread" , &pa_p->OptimaTraceRespread, 1);
            break;
        case f_pa_FailRescue: rddar.readArray("pa_FailRescue" , &pa_p->FailRescue, 1);
            break;
        case f_pa_RescueWalkSteps: rddar.readArray("pa_RescueWalkSteps" , &pa_p->RescueWalkSteps, 1);
            break;
        case f_pa_RescueBudget: rddar.readArray("pa_RescueBudget" , &pa_p->RescueBudget, 1);
            break;
        case f_pa_OptimaStallNetFactor: rddar.readArray("pa_OptimaStallNetFactor" , &pa_p->OptimaStallNetFactor, 1);
            break;
        case f_pa_IpmTwinSplit: rddar.readArray("pa_IpmTwinSplit" , &pa_p->IpmTwinSplit, 1);
            break;
        case f_pa_OptimaTwinLabel: rddar.readArray("pa_OptimaTwinLabel" , &pa_p->OptimaTwinLabel, 1);
            break;
        case f_pa_PhaseSmoothing: rddar.readArray("pa_PhaseSmoothing" , &pa_p->PhaseSmoothing, 1);
            break;
        case f_pa_IpmBalanceStep: rddar.readArray("pa_IpmBalanceStep" , &pa_p->IpmBalanceStep, 1);
            break;
        case f_pa_PsscCleanupBudget: rddar.readArray("pa_PsscCleanupBudget" , &pa_p->PsscCleanupBudget, 1);
            break;
        case f_pa_DcMinMolecule: rddar.readArray("pa_DcMinMolecule" , &pa_p->DcMinMolecule, 1);
            break;
        case f_pa_IpmJumpAhead: rddar.readArray("pa_IpmJumpAhead" , &pa_p->IpmJumpAhead, 1);
                break;
        case f_pa_OptimaJumpAhead: rddar.readArray("pa_OptimaJumpAhead" , &pa_p->OptimaJumpAhead, 1);
            break;
        case f_pa_TracePolish: rddar.readArray("pa_TracePolish" , &pa_p->TracePolish, 1);
            break;
        case f_pa_IpmWarmAbsent: rddar.readArray("pa_IpmWarmAbsent" , &pa_p->IpmWarmAbsent, 1);
            break;
        case f_pa_IpmFullStep: rddar.readArray("pa_IpmFullStep" , &pa_p->IpmFullStep, 1);
            break;
        case f_pa_IpmKktCond: rddar.readArray("pa_IpmKktCond" , &pa_p->IpmKktCond, 1);
            break;
        case f_pa_IpmQrGivens: rddar.readArray("pa_IpmQrGivens" , &pa_p->IpmQrGivens, 1);
            break;
        case f_pa_SatTest: rddar.readArray("pa_SatTest" , &pa_p->SatTest, 1);
            break;
        case f_pa_OptimaCopySwap: rddar.readArray("pa_OptimaCopySwap" , &pa_p->OptimaCopySwap, 1);
            break;
        case f_pa_IpmTwinLabel: rddar.readArray("pa_IpmTwinLabel" , &pa_p->IpmTwinLabel, 1);
            break;
        case f_pa_NoWaterLogO2: rddar.readArray("pa_NoWaterLogO2" , &pa_p->NoWaterLogO2, 1);
            break;
        case f_pa_IpmNoProgressNoSS: rddar.readArray("pa_IpmNoProgressNoSS" , &pa_p->IpmNoProgressNoSS, 1);
            break;
        case f_pa_OptimaTpdReseed: rddar.readArray("pa_OptimaTpdReseed" , &pa_p->OptimaTpdReseed, 1);
                break;
        case f_pa_OptimaExactActivity: rddar.readArray("pa_OptimaExactActivity" , &pa_p->OptimaExactActivity, 1);
            break;
        case f_pa_OptimaHydDissolve: rddar.readArray("pa_OptimaHydDissolve" , &pa_p->OptimaHydDissolve, 1);
            break;
        case f_pa_OptimaWaterCap: rddar.readArray("pa_OptimaWaterCap" , &pa_p->OptimaWaterCap, 1);
            break;
        case f_pa_OptimaStallWindowWarm: rddar.readArray("pa_OptimaStallWindowWarm" , &pa_p->OptimaStallWindowWarm, 1);
            break;
        case f_pa_OptimaEarlyCapWait: rddar.readArray("pa_OptimaEarlyCapWait" , &pa_p->OptimaEarlyCapWait, 1);
            break;
        case f_pa_OptimaColdTieSeed: rddar.readArray("pa_OptimaColdTieSeed" , &pa_p->OptimaColdTieSeed, 1);
            break;
        case f_pa_OptimaFinishPolish: rddar.readArray("pa_OptimaFinishPolish" , &pa_p->OptimaFinishPolish, 1);
            break;
        case f_pa_NativeFinishTarget: rddar.readArray("pa_NativeFinishTarget" , &pa_p->NativeFinishTarget, 1);
            break;
        case f_pa_OptimaLSSkipHessian: rddar.readArray("pa_OptimaLSSkipHessian" , &pa_p->OptimaLSSkipHessian, 1);
            break;
        case f_pa_OptimaDryTrapFloor: rddar.readArray("pa_OptimaDryTrapFloor" , &pa_p->OptimaDryTrapFloor, 1);
            break;
        case f_pa_IpmBrineDryStart: rddar.readArray("pa_IpmBrineDryStart" , &pa_p->IpmBrineDryStart, 1);
            break;
        case f_pa_HopLegCap: rddar.readArray("pa_HopLegCap" , &pa_p->HopLegCap, 1);
            break;
        case f_pa_HopAcceptRepair: rddar.readArray("pa_HopAcceptRepair" , &pa_p->HopAcceptRepair, 1);
            break;
        case f_pa_HopNoProgTargets: rddar.readArray("pa_HopNoProgTargets" , &pa_p->HopNoProgTargets, 1);
            break;
        case f_pa_HopPHAgree: rddar.readArray("pa_HopPHAgree" , &pa_p->HopPHAgree, 1);
            break;
        case f_pa_OptimaPolishGiveUp: rddar.readArray("pa_OptimaPolishGiveUp" , &pa_p->OptimaPolishGiveUp, 1);
            break;
        case f_pa_IpmWarmMbrOptima: rddar.readArray("pa_IpmWarmMbrOptima" , &pa_p->IpmWarmMbrOptima, 1);
            break;
        case f_pa_FixedAmountCheck: rddar.readArray("pa_FixedAmountCheck" , &pa_p->FixedAmountCheck, 1);
            break;
        case f_pa_NativeRescueCap: rddar.readArray("pa_NativeRescueCap" , &pa_p->NativeRescueCap, 1);
            break;
        case f_pa_OptimaStallNetFloor: rddar.readArray("pa_OptimaStallNetFloor" , &pa_p->OptimaStallNetFloor, 1);
            break;
        case f_pa_OptimaNetDefer: rddar.readArray("pa_OptimaNetDefer" , &pa_p->OptimaNetDefer, 1);
            break;
        case f_pa_OptimaStallReseed: rddar.readArray("pa_OptimaStallReseed" , &pa_p->OptimaStallReseed, 1);
            break;
        case f_pa_OptimaTwinProbe: rddar.readArray("pa_OptimaTwinProbe" , &pa_p->OptimaTwinProbe, 1);
            break;
        case f_pa_OptimaFinishSkip: rddar.readArray("pa_OptimaFinishSkip" , &pa_p->OptimaFinishSkip, 1);
            break;
        case f_pa_SitWaterActivity: rddar.readArray("pa_SitWaterActivity" , &pa_p->SitWaterActivity, 1);
            break;
        case f_pa_DaviesWaterActivity: rddar.readArray("pa_DaviesWaterActivity" , &pa_p->DaviesWaterActivity, 1);
            break;
        case f_pa_SitNeutralSelf: rddar.readArray("pa_SitNeutralSelf" , &pa_p->SitNeutralSelf, 1);
            break;
        case f_pa_SitMolalScale: rddar.readArray("pa_SitMolalScale" , &pa_p->SitMolalScale, 1);
            break;
        case f_pa_SystemWaterMass: rddar.readArray("pa_SystemWaterMass" , &pa_p->SystemWaterMass, 1);
            break;
        case f_pa_OptimaTailTraceTpd: rddar.readArray("pa_OptimaTailTraceTpd" , &pa_p->OptimaTailTraceTpd, 1);
            break;
        case f_pa_OptimaDryTrapStall: rddar.readArray("pa_OptimaDryTrapStall" , &pa_p->OptimaDryTrapStall, 1);
            break;
        case f_pa_OptimaWaterGuard: rddar.readArray("pa_OptimaWaterGuard" , &pa_p->OptimaWaterGuard, 1);
            break;
        case f_pa_OptimaLowRankSolve: rddar.readArray("pa_OptimaLowRankSolve" , &pa_p->OptimaLowRankSolve, 1);
            break;
        case f_pa_OptimaWaterGuardEarly: rddar.readArray("pa_OptimaWaterGuardEarly" , &pa_p->OptimaWaterGuardEarly, 1);
            break;
        case f_pa_WarmFloorSeed: rddar.readArray("pa_WarmFloorSeed" , &pa_p->WarmFloorSeed, 1);
            break;
        case f_pa_IpmTraceSolidWeight: rddar.readArray("pa_IpmTraceSolidWeight" , &pa_p->IpmTraceSolidWeight, 1);
            break;
        case f_pa_IpmWaterLost: rddar.readArray("pa_IpmWaterLost" , &pa_p->IpmWaterLost, 1);
            break;
        case f_pa_AqActivityPrimal: rddar.readArray("pa_AqActivityPrimal" , &pa_p->AqActivityPrimal, 1);
            break;
        case f_pa_PsscLimitBounds: rddar.readArray("pa_PsscLimitBounds" , &pa_p->PsscLimitBounds, 1);
            break;
        case f_pa_IpmMolalEnergy: rddar.readArray("pa_IpmMolalEnergy" , &pa_p->IpmMolalEnergy, 1);
            break;
        case f_pa_OptimaIdealExact: rddar.readArray("pa_OptimaIdealExact" , &pa_p->OptimaIdealExact, 1);
            break;
        case f_pa_OptimaSolutionSecant: rddar.readArray("pa_OptimaSolutionSecant" , &pa_p->OptimaSolutionSecant, 1);
            break;
        case f_pa_IpmTraceSolidStop: rddar.readArray("pa_IpmTraceSolidStop" , &pa_p->IpmTraceSolidStop, 1);
            break;
        case f_pa_OptimaFloorFit: rddar.readArray("pa_OptimaFloorFit" , &pa_p->OptimaFloorFit, 1);
            break;
        case f_pa_OptimaHelperTol: rddar.readArray("pa_OptimaHelperTol" , &pa_p->OptimaHelperTol, 1);
            break;
        case f_pa_OptimaDenseRetry: rddar.readArray("pa_OptimaDenseRetry" , &pa_p->OptimaDenseRetry, 1);
            break;
        case f_pa_PhaseSmoothingMin: rddar.readArray("pa_PhaseSmoothingMin" , &pa_p->PhaseSmoothingMin, 1);
            break;
        case f_pa_AqSmoothingMin: rddar.readArray("pa_AqSmoothingMin" , &pa_p->AqSmoothingMin, 1);
            break;
        case f_pa_OptimaTailRepair: rddar.readArray("pa_OptimaTailRepair" , &pa_p->OptimaTailRepair, 1);
            break;
        case f_pa_PhaseSmoothingNear: rddar.readArray("pa_PhaseSmoothingNear" , &pa_p->PhaseSmoothingNear, 1);
            break;
        case f_pa_PhaseSmoothingFlips: rddar.readArray("pa_PhaseSmoothingFlips" , &pa_p->PhaseSmoothingFlips, 1);
            break;
        case f_pa_IpmColdAbsent: rddar.readArray("pa_IpmColdAbsent" , &pa_p->IpmColdAbsent, 1);
            break;
        case f_pa_OptimaWarmFloorPin: rddar.readArray("pa_OptimaWarmFloorPin" , &pa_p->OptimaWarmFloorPin, 1);
            break;
        case f_pa_OptimaLSWarm: rddar.readArray("pa_OptimaLSWarm" , &pa_p->OptimaLSWarm, 1);
            break;
        case f_pa_OptimaKeepMassCheck: rddar.readArray("pa_OptimaKeepMassCheck" , &pa_p->OptimaKeepMassCheck, 1);
            break;
        case f_pa_OptimaWarmFloorPinSteady: rddar.readArray("pa_OptimaWarmFloorPinSteady" , &pa_p->OptimaWarmFloorPinSteady, 1);
            break;
        case f_pa_OptimaRescaleRepair: rddar.readArray("pa_OptimaRescaleRepair" , &pa_p->OptimaRescaleRepair, 1);
            break;
        case f_pa_OptimaReuse: rddar.readArray("pa_OptimaReuse" , &pa_p->OptimaReuse, 1);
            break;
        case f_pa_OptimaSurfaceCap: rddar.readArray("pa_OptimaSurfaceCap" , &pa_p->OptimaSurfaceCap, 1);
            break;
        case f_pa_DaviesMolalScale: rddar.readArray("pa_DaviesMolalScale" , &pa_p->DaviesMolalScale, 1);
            break;
        case f_pa_HelgesonPublished: rddar.readArray("pa_HelgesonPublished" , &pa_p->HelgesonPublished, 1);
            break;
        case f_pa_LevelCopySplit: rddar.readArray("pa_LevelCopySplit" , &pa_p->LevelCopySplit, 1);
            break;
        case f_pa_MbPivotSplit: rddar.readArray("pa_MbPivotSplit" , &pa_p->MbPivotSplit, 1);
                break;
        case f_pa_OptimaDimReduce: rddar.readArray("pa_OptimaDimReduce" , &pa_p->OptimaDimReduce, 1);
                break;
        case f_pa_MbTrendPhaseDecay: rddar.readArray("pa_MbTrendPhaseDecay" , &pa_p->MbTrendPhaseDecay, 1);
                break;
        case f_tMin: rddar.readArray("tMin" , &pm.tMin, 1);
            break;
        case f_dcMod:   rddar.readArray( "dcMod" , pm.dcMod[0], pm.L, 6 );
            break;
        }
        nfild = rddar.findNext();
    }
    // testing read
    ret = rddar.testRead();
    if( !ret.empty() )
    { ret += " - fields must be read from the MULTY structure";
        Error( "Reading project file", ret );
    }
}


/// Writes Multi to a json/key-value string
/// \param brief_mode - Do not write data items that contain only default values
/// \param with_comments - Write files with comments for all data entries or as "pretty JSON"
std::string TMultiBase::gemipm_to_string( bool addMui, const std::string& test_set_name, bool with_comments, bool brief_mode )
{
    std::stringstream ss;
    write_ipm_format_stream( ss, GEMS3KGenerator::default_type_f, addMui, with_comments, brief_mode, test_set_name );
    return ss.str();
}

/// Reads Multi structure from a json/key-value string
bool TMultiBase::gemipm_from_string( const std::string& data,  DATACH  *dCH, const std::string& test_set_name )
{
    if( data.empty() )
        return false;

    std::stringstream ss;
    ss.str(data);
    read_ipm_format_stream( ss, GEMS3KGenerator::default_type_f, dCH, test_set_name );
    return true;
}

void  TMultiBase::read_ipm_format_stream( std::iostream& stream, GEMS3KGenerator::IOModes  type_f, DATACH  *dCH, const std::string& test_set_name )
{
    switch( type_f )
    {
    case GEMS3KGenerator::f_binary:
        break;
    case GEMS3KGenerator::f_json:
    case GEMS3KGenerator::f_thermofun:
#ifdef USE_NLOHMANNJSON
    {
        io_formats::NlohmannJsonRead in_format( stream, test_set_name, "ipm" );
        from_text_file_gemipm( in_format, dCH );
    }
#else
    {
        io_formats::SimdJsonRead in_format( stream, test_set_name, "ipm");
        from_text_file_gemipm( in_format, dCH );
    }
#endif
        break;
    case GEMS3KGenerator::f_key_value:
    case GEMS3KGenerator::f_kv_thermofun:
    {
        io_formats::KeyValueRead in_format( stream );
        from_text_file_gemipm( in_format, dCH );
    }
        break;
    }
}

void  TMultiBase::write_ipm_format_stream( std::iostream& stream, GEMS3KGenerator::IOModes type_f,
                                           bool addMui, bool with_comments, bool brief_mode, const std::string& test_set_name )
{
    switch( type_f )
    {
    case GEMS3KGenerator::f_binary:
        break;
    case GEMS3KGenerator::f_json:
    case GEMS3KGenerator::f_thermofun:
#ifdef USE_NLOHMANNJSON
    {
        io_formats::NlohmannJsonWrite out_format( stream, test_set_name, with_comments );
        to_text_file_gemipm( out_format, addMui, with_comments, brief_mode );
    }
#else
    {
        io_formats::SimdJsonWrite out_format( stream, test_set_name, with_comments );
        to_text_file_gemipm( out_format, addMui, with_comments, brief_mode );
    }
#endif
        break;
    case GEMS3KGenerator::f_key_value:
    case GEMS3KGenerator::f_kv_thermofun:
    {
        io_formats::KeyValueWrite out_format( stream );
        to_text_file_gemipm( out_format, addMui, with_comments, brief_mode );
    }
        break;
    }
}


#ifdef USE_NLOHMANNJSON
template void TMultiBase::from_text_file_gemipm<io_formats::NlohmannJsonRead>( io_formats::NlohmannJsonRead& in_format,  DATACH  *dCH );
template void TMultiBase::to_text_file_gemipm<io_formats::NlohmannJsonWrite>( io_formats::NlohmannJsonWrite& out_format, bool addMui, bool with_comments, bool brief_mode );
#else
template void TMultiBase::from_text_file_gemipm<io_formats::SimdJsonRead>( io_formats::SimdJsonRead& in_format,  DATACH  *dCH );
template void TMultiBase::to_text_file_gemipm<io_formats::SimdJsonWrite>( io_formats::SimdJsonWrite& out_format, bool addMui, bool with_comments, bool brief_mode );
#endif
template void TMultiBase::from_text_file_gemipm<io_formats::KeyValueRead>( io_formats::KeyValueRead& in_format,  DATACH  *dCH );
template void TMultiBase::to_text_file_gemipm<io_formats::KeyValueWrite>( io_formats::KeyValueWrite& out_format, bool addMui, bool with_comments, bool brief_mode );

//=============================================================================
// ms_multi_format.cpp

