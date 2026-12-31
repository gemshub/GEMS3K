//-------------------------------------------------------------------
// $Id$
//
/// \file ipm_chemical.cpp
/// Implementation of chemistry-specific functions (concentrations,
/// activity coefficients, adsorption models etc.)
/// for the IPM convex programming Gibbs energy minimization algorithm
//
// Copyright (c) 1992-2012  D.Kulik, S.Dmytriyeva, K.Chudnenko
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


#include <cstring>
#include "ms_multi.h"
#include "v_detail.h"
#include "v_service.h"

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of max.moles of surface species for SACT stabilization
///  to improve IPM-2 convergence at high SACT values.
///  xj0 values are placed as upper kinetic constraints
//
void TMultiBase::XmaxSAT_IPM2()
{
    long int i, j, ja, k, jb, je=0, ist=0, Cj, iSite[6];
    double XS0, xj0, XVk, XSk, XSkC, xj, Mm, rIEPS, xjn;

  if(!pm.DUL )   // not possible to install upper kinetic constraints!
      return;

  for( k=0; k<pm.FIs; k++ )
  { // loop over phases
     jb = je;
     je += pm.L1[k];
     if( pm.PHC[k] != PH_SORPTION )
          continue;

    if( pm.XFA[k] < pm.DSM ) // No sorbent retained by the IPM
        continue;
    if( pm.XF[k]-pm.XFA[k] < std::min( pm.lowPosNum, pm.DcMinM ) ) // may need qd_real in subtraction!
        continue;  // No surface species

    for(i=0; i<6; i++)
        iSite[i] = -1;

    // Extraction of site indices
    for( j=jb; j<je; j++ )
    {
        ja = j - ( pm.Ls - pm.Lads );
        if( pm.SATT[ja] != SAT_SOLV )
        {
            if( pm.DCC[j] == DC_PEL_CARRIER || pm.DCC[j] == DC_SUR_MINAL ||
                    pm.DCC[j] == DC_SUR_CARRIER ) continue;
/*!!!!!!*/  ist = pm.SATX[ja][XL_ST]; // / MSPN; MSPN = 2 - number of EDL planes
            continue;
        }
/*!!!!!!*/  ist = pm.SATX[ja][XL_ST]; //  / MSPN;
        iSite[ist] = j;     // To be checked !!!
    }

    for( j=jb; j<je; j++ )
    { // Loop over DCs
        if( pm.X[j] <= std::min( pm.lowPosNum, pm.DcMinM ) )
            continue;  // This surface DC has been killed by the IPM
        rIEPS = base_param()->IEPS;
        ja = j - ( pm.Ls - pm.Lads );

        switch( pm.DCC[j] )  // code of species class
        {
        default: // pm.lnGam[j] = 0.0;
            continue;
        case DC_SSC_A0:
        case DC_SSC_A1:
        case DC_SSC_A2:
        case DC_SSC_A3:
        case DC_SSC_A4:
        case DC_WSC_A0:
        case DC_WSC_A1:
        case DC_WSC_A2:
        case DC_WSC_A3:
        case DC_WSC_A4:
        case DC_SUR_GROUP:
        case DC_IEWC_B:
        case DC_SUR_COMPLEX:
        case DC_SUR_IPAIR:
        case DC_IESC_A:
            // Calculate ist - index of surface type
/*!!!!!!*/  ist = pm.SATX[ja][XL_ST]; // / MSPN;
            // Cj - index of carrier DC
            Cj = pm.SATX[ja][XL_EM];
            if( Cj < 0 )
            {  // Assigned to the whole sorbent
                XVk = pm.XFA[k];
                Mm = pm.FWGT[k] / XVk;
            }
            else
            { // Assigned to one of the sorbent end-members
                XVk = pm.X[Cj];
                if( XVk < pm.DSM/10.0 )
                    continue; // This end-member is zeroed off by IPM
                Mm = pm.MM[Cj] * XVk/pm.XFA[k];  // mol.mass
            }
            XSk = pm.XFTS[k][ist]; // Tot.moles of sorbates on surf.type
            xj = pm.X[j];  // Current moles of this surf.species
//            a=1.0;  Frumkin factor - reserved for extension to FFG isotherm
            switch( pm.SATT[ja] )
            {
            case SAT_COMP: // Competitive surface species on a surface type
                if( iSite[ist] < 0 )
                    xjn = 0.0;
                else xjn = pm.X[iSite[ist]]; // neutral site does not compete!
                XS0 = std::max(pm.MASDT[k][ist], pm.MASDJ[ja][PI_DEN]);
                XS0 = XS0 * XVk * Mm / 1e6 * pm.Nfsp[k][ist];
                            // expected total in moles
                XSkC = XSk - xjn - xj; // occupied by the competing species
                if( XSkC < 0.0 )
                    XSkC = rIEPS;
                xj0 = XS0 - XSkC;    // expected moles of this sorbate
                if( xj0 > pm.lnSAC[ja][3] )
                    xj0 = pm.lnSAC[ja][3];
                if( xj0 < rIEPS )
                   xj0 = rIEPS;  // ensuring that it will not zero off
                pm.DUL[j] = xj0;
                break;
            case SAT_L_COMP:
            case SAT_QCA_NCOMP:
            case SAT_QCA1_NCOMP:
            case SAT_QCA2_NCOMP:
            case SAT_QCA3_NCOMP:
            case SAT_QCA4_NCOMP:
            case SAT_BET_NCOMP:
            case SAT_FRUM_COMP:
            case SAT_FRUM_NCOMP:
            case SAT_PIVO_NCOMP:
            case SAT_VIR_NCOMP:
            case SAT_NCOMP: // Non-competitive surface species
                 xj0 = fabs( pm.MASDJ[ja][PI_DEN] ) * XVk * Mm / 1e6
                      * pm.Nfsp[k][ist]; // in moles
                 pm.DUL[j] = xj0 - rIEPS;
                break;
            case SAT_SOLV:  // Neutral surface site (e.g. >O0.5H@ group)
                rIEPS = base_param()->IEPS;
                XS0 = (std::max( pm.MASDT[k][ist], pm.MASDJ[ja][PI_DEN] ));
                XS0 = XS0 * XVk * Mm / 1e6 * pm.Nfsp[k][ist]; // in moles

                pm.DUL[j] =  XS0 - rIEPS;
                if( pm.DUL[j] <= rIEPS )
                   pm.DUL[j] = rIEPS;
                break;
// New methods added by KD 13.04.04
            case SAT_INDEF: // No SAT calculation
            default:        // pm.lnGam[j] = 0.0;
                break;
            }
        }
     }  // j
  } // k
}

/* // clearing pm.DUL constraints!
void TMultiBase::XmaxSAT_IPM2_reset()
{
    long int j, ja, k, jb, je=0;

  if(!pm.DUL )   // no upper kinetic constraints!
      return;

  for( k=0; k<pm.FIs; k++ )
  { // loop on phases
     jb = je;
     je += pm.L1[k];
     if( pm.PHC[k] != PH_SORPTION )
          continue;

    for( j=jb; j<je; j++ )
    { // Loop for DC
      ja = j - ( pm.Ls - pm.Lads );
      if( pm.lnSAC && ja >= 0 && ja < pm.Lads )
          pm.DUL[j] = pm.lnSAC[ja][3];  // temp. storing initial DUL constr.
    }  // j
  } // k
}
*/
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating value of dual chemical potential of j-th dependent component
///     performance optimized version  (February 2007)
double TMultiBase::DC_DualChemicalPotential( double U[], double AL[], long int N, long int j )
{
   long int i, ii;
   double Nu = 0.0;
   for( i = arrL[j]; i < arrL[j+1]; i++ )
   {
      ii = arrAN[i];
      if( ii >= N )
         continue;
      Nu += U[ii]*(AL[ii]);
   }
   return Nu;
}
//    for( long int i=0; i<N; i++ )  // obsolete straightforward loop
//         Nu += U[i]*AL[i];
//

///  This overloaded method sets kinetic constraints according to given
///  concentration units. InitState: true - reset constraints (only SIA mode)
/// false - use kinetic constraints as they are.
//
void TMultiBase::Set_DC_limits( bool InitState )
{
    double XFL, XFU, XFS=0., XFM, MWXW, MXV, XL=0., XU=0.;
    long int jb, je, j,k, MpL;
    char tbuf[300];

    if( !pm.PLIM )
        return;  // no metastability limits to be set

    if( InitState == true )
    {
        CalculateConcentrations( pm.X, pm.XF, pm.XFA );
        for(k=0; k<pm.FI; k++)
            XFS+=pm.XF[k];  // calculate sum of moles in all phases
    }
    if( XFS < pm.DSM )
      return; // this is automatic initial guess
    jb=0;
    for( k=0; k<pm.FI; k++ )
    { // cycle over phases
        je=jb+pm.L1[k];
//        XFM=0.;
        MWXW =0.;
        MXV = 0.;
        XFL = 0.;
        XFU = 1e6;
//        if( pm.XF[k] < pm.DSM )
//            goto NEXT_PHASE;
        XFM = pm.FWGT[k]; // Mass of a phase
        if((InitState == true) && (pm.XF[k] >= pm.DSM))
        {
            MWXW = XFM/pm.XF[k];         // current molar mass of phase
            MXV = pm.FVOL[k]/pm.XF[k]; // current molar volume of phase
        }
        // Check codes for phase DC
        MpL=0;
        for( j=jb; j<je; j++ )
            if( pm.RLC[j] != NO_LIM )
                MpL = 1;

        if( k < pm.FIs )
        {					// Temporary workaround - DK  13.12.2007
            if( pm.RFLC[k] == NO_LIM && !MpL )
            { // check type restrictions on phase
                goto NEXT_PHASE;
            }
            if( InitState == true )
            {
                switch( pm.RFSC[k] )
                { // check scale restrictions on phase in all system
                case QUAN_MOL:
                    XFL = pm.PLL[k];
                    XFU = pm.PUL[k];
                    break;
                case CON_MOLAL:
                    XFL = pm.PLL[k]*pm.GWAT/H2O_mol_to_kg;
                    XFU = pm.PUL[k]*pm.GWAT/H2O_mol_to_kg;
                    break;
                case CON_MOLFR:
                    XFL = pm.PLL[k]*XFS;
                    XFU = pm.PUL[k]*XFS;
                    break;
                case CON_WTFR:   if(MWXW < 1e-15) break;  // Temp.fix
                    XFL = pm.PLL[k]*pm.MBX/MWXW;
                    XFU = pm.PUL[k]*pm.MBX/MWXW;
                    break;
                case CON_VOLFR:   if(MXV < 1e-15) break; // Temp.fix
                    XFL = pm.PLL[k]*pm.VXc/MXV;
                    XFU = pm.PUL[k]*pm.VXc/MXV;
                    break;
                default:
                    XFL = 0.0;
                    XFU = 1e6;
                    break; // do more?
               }
               if( XFU < 0.0 ) XFU = 0.0;
               if( XFU > 1e6 ) XFU = 1e6;
               if( XFL < 0.0 ) XFL = 0.0;
               if( XFL > 1e6 ) XFL = 1e6;
               pm.PLL[k] = XFL;
               pm.PUL[k] = XFU;
            }
        }
        for( j=jb; j<je; j++ )
        { // loop over DCs
            if( pm.RLC[j] == NO_LIM )
                continue;
            if( InitState == false )
            {
                XU = pm.DUL[j];
                XL = pm.DLL[j];
            }
            else {  // Initial guess == true
                switch( pm.RSC[j] ) // get initial limits
                {
                case QUAN_MOL:
                    XU = pm.DUL[j];
                    XL = pm.DLL[j];
                    break;
                case CON_MOLAL:
                    XU = pm.DUL[j]*pm.GWAT/H2O_mol_to_kg;
                    XL = pm.DLL[j]*pm.GWAT/H2O_mol_to_kg;
                    break;
                case CON_MOLFR:
                    XU = pm.DUL[j]*XFU;
                    XL = pm.DLL[j]*XFL;
                    break;
                case CON_WTFR:
                    if( pm.MM[j] > 1e-15 )
                    {
                       XU = pm.DUL[j]*XFU*MWXW / pm.MM[j];
                       XL = pm.DLL[j]*XFL*MWXW / pm.MM[j];
                    }
                    break;
                case CON_VOLFR:
                    if( pm.Vol[j] > 1e-15 )
                    {
                       XU = pm.DUL[j]*XFU*MXV / pm.Vol[j];
                       XL = pm.DLL[j]*XFL*MXV / pm.Vol[j];
                    }
                    break;
                default:
                    ; // do more
                }
                // check combine
                if( XU < 0.0 ) XU = 0.0;
                if( XU > 1e6 ) XU = 1e6;
                if( XL < 0.0 ) XL = 0.0;
                if( XL > 1e6 ) XL = 1e6;
                // only a phase with one species must have its species limits inside the phase limits
                if( je - jb == 1 && XU > XFU )
                {
     //               JJ = j;
    //                KK = k;
                    sprintf( tbuf, "Inconsistent upper DC metastability limits j=%ld k=%ld XU=%g XFU=%g",
                             j, k, XU, XFU );
                    Error( "E11IPM: Set_DC_limits(): ",tbuf );
    //                XU = XFU; // - pm.lowPosNum;
                }
                if( je - jb == 1 && XL < XFL )
                {
    //                JJ = j;
    //                KK = k;
                    sprintf( tbuf, "Inconsistent lower DC metastability limits j=%ld k=%ld XL=%g XFL=%g",
                             j, k, XL, XFL );
                    Error( "E12IPM: Set_DC_limits(): ",tbuf );
    //                XL = XFL; // - pm.lowPosNum;
                }
                pm.DUL[j]=XU;
                pm.DLL[j]=XL;
            }
        }   // j
NEXT_PHASE:
        jb = je;
    }  // k
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating total amounts of phases
//
void TMultiBase::TotalPhasesAmounts( double X[], double XF[], double XFA[] )
{
    long int jj, j, i, k;
    double XFw, XFs, x;

    j=0;
    for( k=0; k< pm.FI; k++ )
    { // cycle by phases
        i=j+pm.L1[k];
        XFw = 0.0;
        XFs=0.0; // calculating mole amount of carrier (solvent/sorbent)
        for(jj=j; jj<i; jj++)
        {
            x = X[jj];
            if( pm.DCCW[jj] == DC_ASYM_CARRIER && pm.FIs )
                XFw += x;
            else XFs += x;
        }
        XF[k] = XFw + XFs;
        if( k < pm.FIs )
            XFA[k] = XFw;
        j=i;
    }

}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Corrections to primal chemical potentials F0[j]
///  of j-th species in k-th phase among IPM main iterations.
///  Returns double value of corrected chem. potential.
///  If error, returns +7777777 J/mole.
//  Last modif. 05 Jan 2000 by DK to include BSM EDL model.
double TMultiBase::DC_PrimalChemicalPotentialUpdate( long int j, long int k )
{
    long int ja=0, ist, isp, jc=-1;
    double F0=0.0, Fold, dF0, Mk=0.0, Ez, psiA, psiB, CD0, CDb, ObS;
    double FactSur, FactSurT;
    const BASE_PARAM *pa_p = base_param();

    Fold = pm.F0[j];
    if( pm.FIat > 0 && j < pm.Ls && j >= pm.Ls - pm.Lads )
    {
        ja = j - ( pm.Ls - pm.Lads );
        jc = pm.SATX[ja][XL_EM];
// Workaround 08.02.2011 by DK to prevent crash on inconsistent sorption DC
        if( jc >= pm.L1[k] )
            jc = -1;
    }
    // Mk is used only by the sorption species, which need Lads and FIat.
    if( k < pm.FIs && pm.XFA[k] > 1e-12 && pm.Lads && pm.FIat )
    {
           if( jc < 0 ) // phase (carrier) molar mass g/mkmol
              Mk = pm.FWGT[k]/pm.XFA[k]*1e-6;
           else Mk = pm.MM[jc]*(pm.X[jc]/pm.XFA[k])*1e-6;
        // DC carrier molar mass g/mkmol
    }
    switch( pm.DCC[j] )
    { // analyse species class code
    case DC_SCP_CONDEN:
    case DC_AQ_PROTON:
    case DC_AQ_ELECTRON:
    case DC_AQ_SPECIES:
case DC_AQ_SURCOMP:
case DC_SCM_SPECIES:
    case DC_GAS_COMP:
    case DC_GAS_H2O:
    case DC_GAS_CO2:
    case DC_GAS_H2:
    case DC_GAS_N2:
    case DC_AQ_SOLVENT:
    case DC_AQ_SOLVCOM:
    case DC_SOL_IDEAL:
    case DC_SOL_MINOR:
    case DC_SOL_MAJOR:
    case DC_SOL_MINDEP:
    case DC_SOL_MAJDEP:
        F0 = pm.lnGmM[j];
        break;
        // adsorption
    case DC_SSC_A0:
    case DC_SSC_A1:
    case DC_SSC_A2:
    case DC_SSC_A3:
    case DC_SSC_A4:
    case DC_WSC_A0:
    case DC_WSC_A1:
    case DC_WSC_A2:
    case DC_WSC_A3:
    case DC_WSC_A4:
    case DC_SUR_GROUP:
    case DC_SUR_COMPLEX:
    case DC_SUR_IPAIR:
    case DC_IESC_A:
    case DC_IEWC_B:
        if( !pm.Lads || !pm.FIat )   // Foolproof - to prevent crash DK 22.12.2009
            break;
        F0 = pm.lnGmM[j]; /* + pm.lnGam[j]; */
        // get ist - index of surface type and isp - index of surface plane
/*!!!!!*/  ist = pm.SATX[ja][XL_ST];  // / MSPN;
/*!!!!!*/  isp = pm.SATX[ja][XL_SP]; // % MSPN;
        CD0 = pm.MASDJ[ja][PI_CD0];  // species charge that goes into 0 plane
        CDb = pm.MASDJ[ja][PI_CDB];  // species charge that goes into B plane
        ObS = pm.MASDJ[ja][PI_DEN];  // obsolete - the sign for outer-sphere charge
        if( ObS >= 0.0 )
            ObS = 1.0;
        else ObS = -1.0;
        psiA = pm.XpsiA[k][ist];
        psiB = pm.XpsiB[k][ist];
        Ez = double(pm.EZ[j]);
        if( !isp )  // This is the 0 (A) plane species
        {
            if( fabs( CD0 ) > 1e-20 )  // Doubtful...
                Ez = CD0;
            F0 += psiA * Ez * pm.FRT;
        }
        else  // This is B plane
        {
            if( pm.SCM[k][ist] == SC_MTL || pm.SCM[k][ist] == SC_MXC )
            { // Modified TL: Robertson, 1997; also XTLM Kulik 2002
                  if( fabs( CDb ) > 1e-20 )  // Doubtful...
                      Ez = CDb;
                  F0 += psiB * Ez * pm.FRT;
            }
            if( pm.SCM[k][ist] == SC_TLM )
            {
// New CD version of TLM  added 25.10.2004
               if( fabs( CD0 ) > 1e-20 && fabs( CDb ) > 1e-20 )
                  F0 += ( psiA*CD0 + psiB*CDb )* pm.FRT;
             // see also Table 4 in Zachara & Westall, 1999
             // Old version:  TLM Hayes & Leckie, 1987 uses the sign indicator at density
                else {
                  if( ObS < 0 )
                  {
                      Ez -= 1.0;
                      F0 += ( psiA + Ez * psiB )* pm.FRT;
                  }
                  else
                  {
                      Ez += 1.0;
                      F0 += ( Ez * psiB - psiA )* pm.FRT;
                  }
               }
            }
            else if( pm.SCM[k][ist] == SC_BSM || pm.SCM[k][ist] == SC_CCM || pm.SCM[k][ist] == SC_ISCCM )
            { // Basic Stern model, Christl & Kretzschmar, 1999
            // New CD version of TLM  added 25.10.2004
               if( fabs( CD0 ) > 1e-20 && fabs( CDb ) > 1e-20 )
                  F0 += ( psiA*CD0 + psiB*CDb )* pm.FRT;
                else {
                  if( ObS < 0 )
                  {
                      Ez -= 1.0;
                      F0 += ( psiA + Ez * psiB )* pm.FRT;
                  }
                  else
                  {
                      Ez += 1.0;
                      F0 += ( Ez * psiB - psiA )* pm.FRT;
                  }
               }
            }
        }
        if( Mk > 1e-9 )  // Mk is carrier molar mass in g/mkmol
        {   // Correction for standard density, surface area and surface type fraction
                FactSur = Mk * (pm.Aalp[k]) * pa_p->DNS*1.66054;
        	    // FactSur is adsorbed mole amount at st. surf. density per mole of solid carrier
                FactSurT = FactSur * (pm.Nfsp[k][ist]);
                if( pm.SCM[k][ist] == SC_MXC || pm.SCM[k][ist] == SC_NNE ||
                    pm.SCM[k][ist] == SC_IEV )
                                                // F0 -= log( Mk * (pm.Nfsp[k][ist]) *
                                                // (pm.Aalp[k]) * pa->p.DNS*1.66054 );
                  F0 -= log( FactSurT );
            else  F0 -= log( FactSurT );
                                // F0 -= log( Mk * (pm.Nfsp[k][ist]) *
                                // (pm.Aalp[k]) * pa->p.DNS*1.66054 );
            F0 -= FactSur / ( 1. + FactSur );
                                // F0 -= (pm.Aalp[k])*Mk*pa->p.DNS*1.66054 /
                                // ( 1.0 + (pm.Aalp[k])*Mk*pa->p.DNS*1.66054 );
        }
        break;
    case DC_PEL_CARRIER:
    case DC_SUR_MINAL:  // constant charge of carrier - not completed
    case DC_SUR_CARRIER: // Mk is carrier molar mass in g/mkmol
        if( !pm.Lads || !pm.FIat )   // Foolproof - to prevent crash DK 22.12.2009
            break;
        FactSur = Mk * (pm.Aalp[k]) * pa_p->DNS*1.66054;
        F0 -= FactSur / ( 1. + FactSur );
        F0 += FactSur;
        break;
    }
    F0 += pm.lnGam[j];

    if( k >= pm.FIs )
        return F0;
    // Smoothing procedure for highly non-ideal systems
    if( pm.sMod[k][SGM_MODE] != SM_IDEAL )  // check this condition for sublattice SS models!
            // || pm.sMod[k][SCM_TYPE] != SC_NNE )  // changed, 14.07.2009 (TW)
    {
        // pa_PhaseSmoothingMin, pa_AqSmoothingMin: a smaller change is not smoothed
        const bool aqLike = pm.PHC[k] == PH_AQUEL || pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL;
        double SmoSensT = aqLike ? base_param()->AqSmoothingMin : base_param()->PhaseSmoothingMin;
        dF0 = F0 - Fold;
        // Optima switches smoothing off; skip the blend there, since Fold + (F0 - Fold) rounds F0 away when Fold is huge.
        // pa_PhaseSmoothing = 1: in a mixed phase other than the aqueous, sorption and polyelectrolyte phases, the
        // update of a species is damped by the phase's own non-ideality, 1/(1 + sum of x|ln gamma|), unless it kept its
        // sign since the last step (a steady drift, not damped). The aqueous, sorption and
        // polyelectrolyte phases keep the pa_AG/pa_DGC rule. 0: the pa_AG/pa_DGC rule for every phase.
        double sf = SmoothingFactor();
        if( base_param()->PhaseSmoothing == 1 && !optima_disable_smoothing
            && pm.PHC[k] != PH_AQUEL && pm.PHC[k] != PH_SORPTION && pm.PHC[k] != PH_POLYEL )
        {
            std::vector<double>& prevD = smoothPrevD_;
            if( (long int)prevD.size() != pm.L || pm.IT < smoothPrevIT_ )
                prevD.assign( (size_t)pm.L, 0. );
            if( (long int)smoothFlips_.size() != pm.L || pm.IT < smoothPrevIT_ )
                smoothFlips_.assign( (size_t)pm.L, 0 );
            // pa_PhaseSmoothingNear, pa_PhaseSmoothingFlips: the low limit pa_PhaseSmoothingMin acts only near the
            // solution and only on a species whose change keeps flipping sign; otherwise the aqueous limit is used.
            long int& flips = smoothFlips_[(size_t)j];
            if( dF0 * prevD[(size_t)j] < 0. ) flips++;
            else if( dF0 * prevD[(size_t)j] > 0. ) flips = 0;
            const double nearLimit = base_param()->PhaseSmoothingNear;
            if( ( nearLimit > 0. && !( pm.PCI > 0. && pm.PCI < nearLimit ) ) || flips < base_param()->PhaseSmoothingFlips )
                SmoSensT = std::max( SmoSensT, base_param()->AqSmoothingMin );
            smoothPrevIT_ = pm.IT;
            sf = 1.;
            if( !( dF0 * prevD[(size_t)j] > 0. ) && pm.XF[k] > 0. )
            {
                // the phase sum is the same for every species of the phase in one activity loop, so it is kept
                if( smoothC8Phase_ != k )
                {
                    long int jb = 0;
                    for( long int q = 0; q < k; q++ ) jb += pm.L1[q];
                    double c8 = 1.;
                    for( long int i = jb; i < jb + pm.L1[k]; i++ )
                        c8 += pm.X[i] / pm.XF[k] * fabs( pm.lnGam[i] );
                    smoothC8_ = c8;
                    smoothC8Phase_ = k;
                }
                sf = 1. / smoothC8_;
            }
            prevD[(size_t)j] = dF0;
        }
        if( !optima_disable_smoothing && pm.X[j] > std::min( pm.lowPosNum, pm.DcMinM ) && fabs( dF0 ) >= SmoSensT )
       	    F0 = Fold + dF0 * sf;    // Changed 18.06.2008 DK
    }
    return F0;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of DC primal chemical potential F.
/// From moles of DC Y[], total moles of phase YF[] and DC partial
/// molar Gibbs energy gT (obtained from pm.G[]) which includes
/// activity coefficient terms.
/// On error returns F = +7777777.
double TMultiBase::DC_PrimalChemicalPotential(
    double G,      ///< gT0+gEx
    double logY,   ///< ln x
    double logYF,  ///< ln Xa
    double asTail, ///< asymmetry non-log term or 0 for symmetric phases
    double logYw,  ///< ln Xv
    char DCCW      ///< generalized species class code
)
{
    double F;
    switch( DCCW )
    {
    case DC_SINGLE:
        F = G;
        break;
    case DC_ASYM_SPECIES:
        F = G + logY - logYw + asTail;
        break;
    case DC_ASYM_CARRIER:
        F = G + logY - logYF + asTail + 1.0 -
            1.0/(1.0 - asTail);
        break;
    case DC_SYMMETRIC:
        F = G + logY - logYF;
        break;
    default:
        F = 7777777.;
    }
    return F;
}


// Kernel functions of IPM - rewritten by DK for adsorption
//
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// VJ - Update of primal chemical potentials
//
void
TMultiBase::PrimalChemicalPotentials( double F[], double Y[], double YF[], double YFA[] )
{
    long int i,j,k;
    double NonLogTerm=0., v, Yf; // v is debug variable

    for( j=0; j<pm.L; j++)
       F[j] =0;

    j=0;
    for( k=0; k<pm.FI; k++ )
    { // loop over phases
        i=j+pm.L1[k];
//        if( YF[k] <= pm.lowPosNum*100. || ( pm.PHC[k] == PH_AQUEL &&
//        ( YF[k] <= TProfil::pm->pa.p.XwMin || Y[pm.LO] <= pm.lowPosNum*1e3 )))
        if( pm.L1[k] == 1L && YF[k] < pm.PhMinM )
        	goto NEXT_PHASE;
        if( YF[k] <= pm.DSM || ( pm.PHC[k] == PH_AQUEL &&
            ( YF[k] <= pm.DSM || Y[pm.LO] <= pm.XwMinM )))
            goto NEXT_PHASE;

        pm.YFk = 0.0;
        Yf= YF[k]; // calculate number of moles of carrier
        if( pm.FIs && k<pm.FIs )
            pm.YFk = YFA[k];
        if( Yf >= 1e6 )
        {                 // error - will result in zerodivide!
           Error( "E13IPM: PrimalChemicalPotentials():",
                  std::string("Broken phase amount from primal approximation: Phase "+
                  name_for_message(pm.SF[k],20)+" Yf= "+std::to_string(Yf)));
//           Yf = pm.YFk;
        }
//        if( pm.YFk > pm.lowPosNum*10. )
        if( ( pm.PHC[k] == PH_AQUEL && pm.YFk >= pm.XwMinM )
                        || ( pm.PHC[k] == PH_SORPTION && pm.YFk >= pm.ScMinM )
                        || ( pm.PHC[k] == PH_POLYEL && pm.YFk >= pm.ScMinM ) )
        {
            pm.logXw = log(pm.YFk);

            if( AqNonLogTerm( k ) )
            {
               NonLogTerm = 1.- pm.YFk / Yf;
            }
#ifdef NOMUPNONLOGTERM
NonLogTerm = 0.0;
#endif
        }
        if( pm.L1[k] > 1 )
        {
            pm.logYFk = log( Yf );
        }
        if( pm.PHC[k] == PH_AQUEL )
        {    // ln moles of solvent in aqueous phase
            pm.Yw = pm.YFk;
            pm.aqsTail = NonLogTerm;
        }
        for( ; j<i; j++ )
        { //  cycle by DC
            if( Y[j] < std::min( pm.DcMinM, pm.lowPosNum ))
                continue;  // exception by minimum DC quantity
                           // calculate chemical potential of j-th DC
            v = DC_PrimalChemicalPotential( pm.G[j], log(Y[j]), pm.logYFk,
                              NonLogTerm, pm.logXw, pm.DCCW[j] );
            F[j] = v;
       }   // j
NEXT_PHASE:
        j = i;
    }  // k
    if( pm.Yw >= pm.DSM ) // pm.lowPosNum*1e3 )
        pm.logXw = log(pm.Yw);
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of a species contribution to the total Gibbs energy G(X)
/// of the system. On error returns +7777777.
//
double TMultiBase::DC_GibbsEnergyContribution(
    double G,      ///< gT0+gEx
    double x,      ///< x - mole amount of species
    double logXF,  ///< ln Xa - mole amount of phase
    double logXw,  ///< ln Xv - mole amount of the solvent/sorbent
    char DCCW      /// generalized species class code
)
{
    double Gi;

    switch( DCCW )
    {
    case DC_ASYM_SPECIES:
        Gi = x * ( G + log(x) - logXw );
        break;
    case DC_ASYM_CARRIER:
    case DC_SYMMETRIC:
        Gi = x * ( G + log(x) - logXF );
        break;
    case DC_SINGLE:
        Gi = G * x;
        break;
    default:
        Gi = 7777777.;
    }
    return Gi;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of the total Gibbs energy of the system G(X)
/// and copying of Y, YF vectors into X,XF, respectively.
///  Parameter LM is the IPM step size for calculation of new
///  quantities of all species (vector X[]) using the direction
///  of descent (MU[] vector). If LM == 0, this function
///  just copies vector Y[] into X[].
///  \return of G(X) in moles.
//
// pa_IpmMolalEnergy: the water term per mole of water in the energy of the molality scale, from the start point of the step
static thread_local bool s_molalOn = false;
static thread_local bool s_molalLast = false;   // the scale of the last GX() step
static thread_local double s_molalW = 0.;
static thread_local bool s_moleScale = false;   // the model is on the mole fraction scale (pa_HelgesonPublished): s_molalW is ln x(H2O) at the start

double TMultiBase::GX( double LM  )
{
    g_solverWork.gx++;
    long int i;
    // pa_IpmMolalEnergy: on the molality scale, the slope of the energy along the step must equal the chemical potentials
    // that give the step. The solute terms use ln(n/n_w) - 1; the water term is linear, from the start point of the step.
    // On the mole fraction scale, all terms use ln x; the ln x(H2O) in the activity coefficients is that of the start point.
    s_molalOn = false;
    const bool molal = MolalEnergyOn();
    const long int nAq = molal ? pm.L1[0] : 0;   // the aqueous phase is phase 0
    double ya = 0.;                              // its total amount at the start point, summed in the loops below

    if( LM < pm.lowPosNum )     // copy vector Y into X
    {
        for( i=0; i<nAq; i++ )
        {
            ya += pm.Y[i];
            pm.X[i] = pm.Y[i];
        }
        for( ; i<pm.L; i++ )
            pm.X[i]=pm.Y[i];
    }
    else  // calculate new values of X
    {
        // gradient vector pm.MU - the direction of descent!
        // This truncation to exact zero is where native's exact zeros come from (most of
        // them appear before PSSC runs). An interior-point method on a box with a positive
        // lower bound cannot do this; it can only approach the bound.
        for( i=0; i<nAq; i++ )
        {
            const double y = pm.Y[i];
            ya += y;
            pm.X[i] = y+LM*pm.MU[i];
            if( pm.X[i] <  pm.DcMinM )
                pm.X[i]=0.;
        }
        for( ; i<pm.L; i++ )
        {
            pm.X[i]=pm.Y[i]+LM*pm.MU[i];
            if( pm.X[i] <  pm.DcMinM )
                pm.X[i]=0.;
        }
    }
    if( molal )
    {
        // the few water species are found by their type code
        double yw = 0.;
        const char* const type = pm.DCCW;
        for( const char* c = type; ( c = static_cast<const char*>( std::memchr( c, DC_ASYM_CARRIER, size_t( type + nAq - c ) ) ) ) != nullptr; c++ )
            yw += pm.Y[c - type];
        if( yw >= pm.XwMinM && ya > yw )
        {   s_molalOn = true;
            s_moleScale = pm.sMod[0][SPHAS_TYP] == SM_AQDHH;
            s_molalW = log( yw / ya ) + ( s_moleScale ? 0. : ( ya - yw ) / yw ); }
    }
    // calculate new total quantities of phases
    TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
    const double FX = GXofX();
    s_molalLast = s_molalOn;
    s_molalOn = false;
    return FX;
}

/// The energy of the amounts pm.X on the same scale as the last GX() step (with its molality-scale water term, if any).
double TMultiBase::GXofXLastScale()
{
    s_molalOn = s_molalLast;
    const double FX = GXofX();
    s_molalOn = false;
    return FX;
}

/// G(X) of the amounts pm.X with the phase totals pm.XF and pm.XFA, using the solver's rules for which phases and species
/// count. Trial = true: the trial energies pm.G[], and pm.logXw / pm.logYFk are set as the solver expects. Trial = false: the
/// converged energies G0 + fDQF + activity term (the same on every solver path), and no member is written.
template<bool Trial>
double TMultiBase::GibbsSumOfX()
{
    long int i, j, k;
    double x, XF, XFw, FX, Gi, Gj, logXw, logYFk, molalW;
    bool molal, moleScale;

    FX = 0.;
    j = 0;
    for( k=0; k<pm.FI; k++ )
    { // loop for phases
        // F0 is damped by the smoothing and can lag behind: the energy of the answer takes the activity coefficients themselves.
        // For sorption phases F0 also holds the surface terms.
        const char ph = pm.PHC[k];
        const bool fromGamma = !Trial && k < pm.FIs && ( ph == PH_AQUEL || ph == PH_GASMIX || ph == PH_FLUID || ph == PH_PLASMA
                               || ph == PH_LIQUID || ph == PH_SIMELT || ph == PH_HCARBL || ph == PH_SINCOND || ph == PH_SINDIS );
        i = j + pm.L1[k];
        logXw = -101.;
        XFw = 0.0;  // mole amount of the solvent/sorbent
        if( pm.FIs && k < pm.FIs )
            XFw = pm.XFA[k];
        if( ( pm.PHC[k] == PH_AQUEL && XFw >= pm.XwMinM )
                || ( pm.PHC[k] == PH_SORPTION && XFw >= pm.ScMinM )
                || ( pm.PHC[k] == PH_POLYEL && XFw >= pm.ScMinM ) )
            logXw = log( XFw );
        if( Trial )
            pm.logXw = logXw;

        XF = pm.XF[k];
        if( !(pm.FIs && k < pm.FIs) )
        {
            if( XF < pm.PhMinM )
                goto NEXT_PHASE;
        }
        else if( XF < pm.DSM && logXw < -100. )
            goto NEXT_PHASE;

        logYFk = log( XF );
        if( Trial )
            pm.logYFk = logYFk;

        // the same for all species of the phase, so they are read once
        molal = Trial && k == 0 && s_molalOn;
        moleScale = molal && s_moleScale;
        molalW = molal ? s_molalW : 0.;
        for( ; j<i; j++ )
        { // DCs (species)
            x = pm.X[j];
            if( x < pm.DcMinM )
                continue;
            Gj = Trial ? pm.G[j] : pm.G0[j] + pm.fDQF[j] + ( fromGamma ? pm.lnGmM[j] + pm.lnGam[j] : pm.F0[j] );
            switch( pm.DCCW[j] )
            {
            case DC_ASYM_SPECIES:
                Gi = x * ( Gj + log(x) - logXw );
                if( molal )
                    Gi += moleScale ? x * ( logXw - logYFk - molalW ) : -x;   // pa_IpmMolalEnergy
                break;
            case DC_ASYM_CARRIER:
            case DC_SYMMETRIC:
                if( molal && !moleScale && pm.DCCW[j] == DC_ASYM_CARRIER )
                    Gi = x * ( Gj + molalW );   // pa_IpmMolalEnergy
                else
                    Gi = x * ( Gj + log(x) - logYFk );
                break;
            case DC_SINGLE:
                Gi = Gj * x;
                break;
            default:
                Gi = 7777777.;
            }
            FX += Gi;
        }   // j
NEXT_PHASE:
        j = i;
    }  // k
    return FX;
}

double TMultiBase::AnswerGibbsEnergy()
{
    return GibbsSumOfX<false>();
}

/// G(X) of the current amounts pm.X, with the phase totals pm.XF and pm.XFA already up to date.
double TMultiBase::GXofX()
{
    const double FX = GibbsSumOfX<true>();
    ipm_logger->trace("GX  {}", FX);
    return FX;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Total Gibbs energy G(X) of the converged system, in RT units, on a basis identical for every
/// solver path. Does not use pm.G[]: native's GEM_IPM() resets pm.G[i] = pm.G0[i] on exit, while the
/// Optima path leaves the energies with activity terms there. Post-solve only: it
/// copies Y into X and refreshes pm.XF/pm.XFA.
double TMultiBase::TotalGibbsEnergy()
{
    for( long int i=0; i<pm.L; i++ )
        pm.X[i] = pm.Y[i];
    TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
    const double FX = GibbsSumOfX<false>();
    ipm_logger->trace("TotalGibbsEnergy  {}", FX);
    return FX;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Conversion of g(T,P) value for DCs into the uniform cj scale.
/// \param k - index of phase, \param j - index DC in phase
/// \return if error code, returns 777777777.
//
double TMultiBase::ConvertGj_toUniformStandardState( double g0, long int j, long int k )
{
    double G, YOF=0;

    G = g0/pm.RT;
    if( pm.YOF )
        YOF = pm.YOF[k];     // should be already normalized (J/mol/RT)
    // Calculation of standard concentration scaling terms
    switch( pm.DCC[j] )
    { // Aqueous electrolyte
    case DC_AQ_PROTON:
    case DC_AQ_ELECTRON:
    case DC_AQ_SPECIES:
    case DC_AQ_SURCOMP:
        G += pm.ln5551;
        // calculate molar mass of solvent
         [[fallthrough]];
    case DC_AQ_SOLVCOM:
    case DC_AQ_SOLVENT:
        if( testTSyst() ) //TSyst::sm->GetSY()->PYOF != S_OFF )
          if( noZero( YOF ) )
        	G += YOF;  // In GEMS3K, YOF[k] is the only way to influence G directly
        break;
    case DC_GAS_COMP: // gases except H2O and CO2
    case DC_GAS_H2O: // index to switch off?
    case DC_GAS_CO2:
    case DC_GAS_H2:
    case DC_GAS_N2:
    case DC_SOL_IDEAL:
    case DC_SOL_MINOR:
    case DC_SOL_MAJOR: // changed by DK on 4.12.2006
    case DC_SOL_MINDEP:
    case DC_SOL_MAJDEP:
case DC_SCM_SPECIES:
        if( pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_FLUID
            || pm.PHC[k] == PH_PLASMA )
        {
//        if( pm.Pparc[j] != 1.0 && pm.Pparc[j] > 1e-30 )
//           G += log( pm.Pparc[j] ); // log partial pressure/fugacity
//        else
               G += log( pm.P ); // log general pressure (changed 04.12.2006)
        }
        // non-electrolyte condensed mixtures
         [[fallthrough]];
    case DC_SCP_CONDEN: // single-component phase
    case DC_SUR_MINAL:
    case DC_SUR_CARRIER:
    case DC_PEL_CARRIER:
        if( testTSyst() )//TSyst::sm->GetSY()->PYOF != S_OFF )
            if( noZero( YOF ) )
                G += YOF;
        break;
        // Sorption phases
    case DC_SSC_A0:
    case DC_SSC_A1:
    case DC_SSC_A2:
    case DC_SSC_A3:
    case DC_SSC_A4:
    case DC_WSC_A0:
    case DC_WSC_A1:
    case DC_WSC_A2:
    case DC_WSC_A3:
    case DC_WSC_A4:
    case DC_SUR_GROUP:
    case DC_SUR_COMPLEX:
    case DC_SUR_IPAIR:
    case DC_IESC_A:
    case DC_IEWC_B:
        G += pm.ln5551;
        break;
    default: // error - returning 7777777
        return 7777777.;
    }
    return G;
}

/// Converting DC class codes into generic internal codes of IPM
//
void TMultiBase::ConvertDCC()
{
    long int i, j, k, iRet=0;
    char DCCW;

    j=0;
    for( k=0; k< pm.FI; k++ )
    { // phase loop
        i=j+pm.L1[k];
        if( pm.L1[k] == 1 )
        {
            pm.DCCW[j] = DC_SINGLE;
            goto NEXT_PHASE;
        }
        for( ; j<i; j++ )
        { // DC loop
            switch( pm.DCC[j] ) // select v_j expression
            {
            case DC_SCP_CONDEN:
                DCCW = DC_SINGLE;
                break;
            case DC_GAS_COMP:
            case DC_GAS_H2O:
            case DC_GAS_CO2:
            case DC_GAS_H2:
            case DC_GAS_N2:
            case DC_SOL_IDEAL:
            case DC_SOL_MINOR:
            case DC_SOL_MAJOR:
            case DC_SOL_MINDEP:
            case DC_SOL_MAJDEP:
case DC_SCM_SPECIES:                
                DCCW = DC_SYMMETRIC;
                break;
            case DC_AQ_PROTON:
            case DC_AQ_ELECTRON:
            case DC_AQ_SPECIES:
            case DC_AQ_SURCOMP:
                DCCW = DC_ASYM_SPECIES;
                break;
            case DC_AQ_SOLVCOM:
            case DC_AQ_SOLVENT:
                DCCW = DC_ASYM_CARRIER;
                break;
            case DC_IESC_A:
            case DC_IEWC_B:
                DCCW = DC_ASYM_SPECIES;
                break;
                // Remapping
            case DC_SUR_GROUP:
            case DC_SUR_COMPLEX:
                DCCW = DC_ASYM_SPECIES;
                pm.DCC[j] = DC_SSC_A0;
                break;
            case DC_SUR_IPAIR:
                DCCW = DC_ASYM_SPECIES;
                pm.DCC[j] = DC_WSC_A0;
                break;
            case DC_SUR_MINAL:
            case DC_SUR_CARRIER:
            case DC_PEL_CARRIER:
                 DCCW = DC_ASYM_CARRIER;
                break;
            default:
                if( isdigit( pm.DCC[j] ))
                {
                    if( pm.PHC[k] == PH_SORPTION ||
                            pm.PHC[k] == PH_POLYEL )
                    {
                        DCCW = DC_ASYM_SPECIES;
                        break;
                    }
                }
                DCCW = DC_SINGLE;
                iRet++;  // error the class code
            }
            pm.DCCW[j] = DCCW;
        }   // j
NEXT_PHASE:
        j = i;
    }  // k
    ErrorIf( iRet>0, "E19IPM: ConvertDCC()", "Invalid DC class code. Memory corruption?");
}

/// Get the index of volume IC ("Vv") for the volume balance constraint
long int TMultiBase::getXvolume()
{
 long int ii, ret = -1;
 for( ii = pm.N-1; ii>=0; ii--)
 {
  if( pm.ICC[ii] == IC_VOLUME )
  { ret = ii; break; }
 }
 return ret;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of Karpov stability criteria for a DC
// Modified for kinetic constraints 05.11.2007, 16.04.2012 by DK
//
double TMultiBase::KarpovCriterionDC(
    double *dNuG,  // logarithmic Nu[j]-c[j] difference - is modified here
    double logYF,  // ln Xa   (Xa is mole amount of the whole phase)
    double asTail, // asymmetry correction (0 for symmetric phases)
    double logYw,  // ln Xw   (Xw is mole amount of solvent)
    double Wx,     // primal mole fraction of this DC
    char DCCW      // Generic class code of DC
)
{
    double Fj = 0.0;  // output phase stability criterion

    if( logYF > -76. && Wx > 1e-33 )    // Check thresholds!
        switch( DCCW ) // expressions for fj
        {
        default: // error code would be needed here !!!
            *dNuG = -228.;
        case DC_SINGLE:
//            Wx = 1.0;
        case DC_SYMMETRIC:
            break;
        case DC_ASYM_SPECIES:
            *dNuG += logYw - logYF - asTail;
            break;
        case DC_ASYM_CARRIER:
            *dNuG += 1.0/(1.0 - asTail) - asTail - 1.0;
        }    
    if( *dNuG < 13.8155 && *dNuG > -228. )
        Fj = exp( *dNuG );  // dual estimate of mole fraction
    if( *dNuG >= 13.8155 )
        *dNuG = 13.8155;
    if( *dNuG <= -228. )
        *dNuG = -228.;
    Fj -= Wx;     // If primal Wx = 0 then this DC is not in L_S set
    return Fj;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of Karpov stability criteria for all phases
// Modifications for metastability-controlled components: DK 16.04.2012
//
void TMultiBase::KarpovsPhaseStabilityCriteria()
{
    std::vector<long int> rough;   // absent mixtures with an index made without activity coefficients
    bool KinConstr, fRestore;
    long int k, j, ii;
    double *EMU,*NMU, YF, Nu, dNuG, Wx, Yj, Fj, sumWx, NonLogTerm = 0.;
    const BASE_PARAM *pa_p = base_param();

    EMU = pm.EMU;
    NMU = pm.NMU;
    for(ii=0; ii<pm.L; ii++ )
        EMU[ii] = NMU[ii]=0.0;
    j=0;
    pm.YMET = 0.0;  // check setup!
    for( k=0; k<pm.FI; k++ )
    { // phases
        ii=j+pm.L1[k];
        pm.Falp[k] = pm.YMET; // metastability parameter
        pm.logXw = -76.;
        pm.logYFk = -76.;

        pm.YFk = 0.0;
        YF= pm.YF[k]; // moles of carrier
        if( pm.FIs && k<pm.FIs )
            pm.YFk = pm.YFA[k];
//        if( pm.PHC[k] == PH_AQUEL ) {
         if( pm.YFk > 1e-33 )   // amount of phase or carrier cannot be less than 1e-33 mol!
            {
               pm.logXw = log(pm.YFk);
               if( AqNonLogTerm( k ) )
               {
                   NonLogTerm = 1.- pm.YFk / YF;
               }
#ifdef NOMUPNONLOGTERM
NonLogTerm = 0.0;
#endif
            }
            else {
               pm.logXw = -76.;
               NonLogTerm = 0.0;
            }
//        }
        if( pm.L1[k] > 1 && YF > 1e-33 )
            pm.logYFk = log( YF );
        else pm.logYFk = -76.;
        if( pm.PHC[k] == PH_AQUEL) // number of moles of solvent
        {
            pm.Yw = pm.YFk;
            pm.aqsTail = NonLogTerm;
        }
// The code below streamlined on 16.04.2012 by DK
        sumWx = 0.0; fRestore = false;
        for( ; j<ii; j++ )
        {
            KinConstr = false;
            Nu = DC_DualChemicalPotential( pm.U, pm.A+j*pm.N, pm.NR, j );
            dNuG = Nu - pm.G[j]; // this is -s_j (6pot paper 1)
            Wx = 0.0;
            Yj = pm.Y[j];
if( YF > pm.DSM )  // if-else rearranged 24.08.2012 DK
{
    if( Yj > pm.DcMinM )
        Wx = Yj / YF; // calculating primal mole fraction of DC
}
else  { // if phase is removed then a saved copy of activity coefficients is used
        //   dNuG += pm.fDQF[j];   // bugfix 28.08.2012 DK
            if( pm.K2 && approximatelyZero( pm.lnGam[j]) && noZero( pm.GamFs[j] ) )
                dNuG -= pm.GamFs[j];
            if( noZero( pm.GamFs[j] ) )
            {
                fRestore = true;
                Wx = pow( 10., (pm.Y_la[j] - pm.GamFs[j]/lg_to_ln ));
            }
            if( pm.L1[k] > 1 && pm.sMod )
            {
                if( pm.sMod[k][SPHAS_TYP] == SM_IDEAL )
                {
                   Wx = pow( 10., pm.Y_la[j] );
                   fRestore = true; // can always insert a simple ideal solution phase
                }
            }
      }
            if( ( pm.DUL[j] < 1e6 && Yj >= ( pm.DUL[j] - pa_p->DKIN ) )
                || ( pm.DLL[j] > 0 && Yj <= ( pm.DLL[j] + pa_p->DKIN ) ) )
                KinConstr = true; // DC with the amount lying on the non-trivial kinetic constraint
            // calculating Karpov stability criteria for DCs
            Fj = KarpovCriterionDC( &dNuG, pm.logYFk, NonLogTerm,
                     pm.logXw, Wx, pm.DCCW[j] );
            NMU[j] = dNuG;  // dNuG is stored for all DCs, not only those in L_S set
            EMU[j] = Fj + Wx; // fix dual mole fraction estimate DK 13.04.2012
            if( KinConstr == false )
                sumWx += EMU[j];
            else
                sumWx += Wx; // under active kinetic constraint, only primal mole fraction is valid!
        } // j
        j = ii;
//        if( pm.L1[k] == 1 )
        pm.Falp[k] = sumWx - 1.;  // generalized Karpov critetion with metastable components
        if( fabs( pm.Falp[k] ) < pm.DSM )
            pm.Falp[k] = 0.;
// Cold start only, so after a warm start an absent mixture can come back
if( pm.L1[k] > 1 && YF <= pm.DSM && fRestore == false && !pm.pNP )
    pm.Falp[k] = -1.;   // provisional - set to
else if( pm.L1[k] > 1 && YF <= pm.DSM && fRestore == false && pm.Falp[k] > pa_p->DF )
    rough.push_back( k );
    }  // k
    for( long int kr : rough )
    {
        const double lg = log10( 1. + pm.Falp[kr] ), checked = CheckedAbsentIndex( kr, lg );
        if( checked < lg ) pm.Falp[kr] = pow( 10., checked ) - 1.;
    }
}

//===================================================================
/// Speciation cleanup subroutine if CleanupStatus is not zero
/// \param  AmountCorrectionThreshold - the maximum DC amount correction that can be cleaned ( 1e-5 )
/// \param  MjuDiffCutoff - normalized chem.pot. difference threshold (dMu = ln a - ln a,dual)
//
/// \return 0 if no subsequent refinement of mass balance is needed;
///         1 if species amounts were cleaned up to more than requested overall mass balance accuracy
///        -1 if cleanup has been done and the degeneration of the chemical system occurred
///         2 solution is seriously distorted and full PhaseSelect3() loop is necessary
///
long int TMultiBase::SpeciationCleanup( double AmountCorrectionThreshold, double MjuDiffCutoff )
{
    long int NeedToImproveMassBalance = 0, L1k, L1kZeroDCs, k, j, jb = 0;
    double MjuPrimal, MjuDual, MjuDiff, Yj, YjDiff=0., YjCleaned;
    double CutoffDistortionMBR = 0.1 * pm.DHBM;
    bool KinConstr, Degenerated = false;
    const BASE_PARAM *pa_p = base_param();

    PrimalChemicalPotentials( pm.F, pm.Y, pm.YF, pm.YFA );
    jb=0;
    for(k=0;k<pm.FI;k++)
    {
       if( ( pm.YF[k] >= pm.DcMinM ) ) // Only in phase present in mass balance!
       {                            // (acc. to definition of the L_S set)
            L1k = pm.L1[k]; // Number of components in the phase
            L1kZeroDCs = 0;
            for(j=jb; j<jb+L1k; j++)
            {
               Yj = YjCleaned = pm.Y[j];
               KinConstr = false;
                // Detecting the DC having the non-trivial kinetic constraint
               // Fixing a very small component constrained from below
               if( pm.DUL[j] < 1e6 && Yj >= pm.DUL[j] ) // Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
               {
                   pm.Y[j] = pm.DUL[j];
                   KinConstr = true;
               }
               if( pm.DLL[j] > 0 && Yj <= pm.DLL[j] )   // Yj <=( pm.DLL[j] + pa->p.DKIN ) )
               { // Fixing a small component constrained from above
                   pm.Y[j] = pm.DLL[j];
                   KinConstr = true;
               }
               if( KinConstr == true )
               {
                   YjDiff = fabs( pm.Y[j] -Yj );
                   if( YjDiff > CutoffDistortionMBR )
                       NeedToImproveMassBalance = 1;
                   if( YjDiff > AmountCorrectionThreshold )
                       NeedToImproveMassBalance = 2;
                   continue;   // skipping DC if it has active non-trivial metastability constraint
               }
//               else
               if( Yj >= pm.DcMinM )
               {   // we check in the Ls set only, except metastability constraints
                  if( ( pm.DUL[j] < 1e6 && Yj > pm.DUL[j] - pa_p->DKIN )
                      || ( pm.DLL[j] > 0 && Yj < pm.DLL[j] + pa_p->DKIN ) )
                      continue; // we don't clean xDC sitting too close to metast. constraints
                  MjuPrimal = pm.F[j];   // normalized
                  MjuDual = pm.Fx[j];    // /pmp->RT; Fixed DK 12.03.2012
                  MjuDiff = MjuPrimal - MjuDual;
                  if( fabs( MjuDiff ) > MjuDiffCutoff )
                  {
                      if( L1k == 1 && MjuDiff > 0. )
                      {  // Pure phase
                         YjCleaned = 0.0; // Cleaning out a "phantom" pure phase
                      }
                      if(L1k > 1)
                      {  // Component of a solution phase
                         // The species is present in a larger or smaller amount than necessary
                           YjCleaned = Yj / exp( MjuDiff );
                      }
                  }
               }
               else if( !(pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL)  )
               {  // component has been zeroed off - primal chemical potential not defined
                    if( L1k == 1 )
                       continue; // L1kZeroDCs++; No way to improve for pure substance
                    else  // possibly lost DC in a solution phase (only estimated mole fraction available)
                       YjCleaned = pm.EMU[j]*pm.YF[k]; // does not work for adsorption yet
               }

               // the corrected amount stays within the limits of the species
               if( pm.DLL[j] > 0. && YjCleaned < pm.DLL[j] )
               {
                   native_trace_decide( "cleanuplimit species=%s corrected=%.6e limit=%.6e",
                                        char_array_to_string( pm.SM[j], MAXDCNAME ).c_str(), YjCleaned, pm.DLL[j] );
                   YjCleaned = pm.DLL[j];
               }
               else if( pm.DUL[j] < 1e6 && YjCleaned > pm.DUL[j] )
                   YjCleaned = pm.DUL[j];
               YjDiff = YjCleaned - Yj;
               if( fabs( YjDiff ) > CutoffDistortionMBR )
               {
                   NeedToImproveMassBalance = 1;
                   if( fabs( YjDiff ) > AmountCorrectionThreshold )
                   {   // Correction was too large
                       NeedToImproveMassBalance = 2;
                       // Temporary: only correction of the size of threshold
                       if( YjDiff > 0. )
                           pm.Y[j] += AmountCorrectionThreshold;
                       else
                           pm.Y[j] -= AmountCorrectionThreshold;
                       }
                       else {  // Reasonable correction
                           pm.Y[j] = YjCleaned;
                       }
                   }
               else {  // Correction that does not affect the mass balance
                          pm.Y[j] = YjCleaned;
               }
               if( pm.Y[j] < pm.DcMinM )
               {  // Corrected amount is too small - DC amount is zeroed off
                   pm.Y[j] = 0.;
//                   DCremoved++;
                   L1kZeroDCs++;
               }
            }  // for j
            if(( pm.L1[k] - L1kZeroDCs <= 1 && k < pm.FIs )
                ||( pm.L1[k] - L1kZeroDCs == 0 && k >= pm.FIs ))
            {   Degenerated = true;
                NeedToImproveMassBalance = 1;
            }
       }
       jb+=pm.L1[k];
   }
   if( NeedToImproveMassBalance )
   { // diagnostics to be implemented
      if( Degenerated && NeedToImproveMassBalance == 1 )
          NeedToImproveMassBalance = -1;
      if( Degenerated && NeedToImproveMassBalance == 2 )
      {  // Diagnostic output here
          NeedToImproveMassBalance = -2;
      }
   }
   return NeedToImproveMassBalance;
}

// Largest amount of a single-species phase the bulk composition can supply: min over the ICs
// it consumes of b_i / a(j,i). Charge rows are skipped. PSSC inserts a lost pure phase at the
// fixed pa_DFYs; on a system whose limiting element is seeded at a trace amount that insertion
// is infeasible and the assemblage never settles, so PhaseSelect() inserts at most this
// amount, once. The same quantity bounds end-members in DetectPhaseCollapseAndReseed().
double TMultiBase::PhaseInsertionCeiling( long int j )
{
    const long int Zlim = pm.N - pm.E;   // ordinary ICs only, as MBR's own loops scan
    double cap = -1.;
    for( long int i = 0; i < Zlim; i++ )
    {
        const double coef = pm.A[ i + j*pm.N ];
        if( coef > 0. )
        {
            const double icBound = pm.B[i] / coef;
            if( cap < 0. || icBound < cap )
                cap = icBound;
        }
    }
    return cap;   // negative if the species consumes no ordinary IC - caller falls back
}

//====================================================================================
/// New simplified PSSC() algorithm   DK 01.05.2010.
/// PhaseSelection() part only looks for phases to be inserted, also checks if some
/// solution phases are unstable. Removal of unstable phases is done afterwards in
/// SpeciationCleanup subroutine if CleanupStatus is not zero.
/// As phase stability criterion, uses (log) phase stability (saturation) index
/// computed from DualTh activities of components and activity coefficients
/// \return 1L if Ok; 0 if one more IPM loop should be done;
///          -1L if 3 loops did not fix the problem
//
long int TMultiBase::PhaseSelectionSpeciationCleanup( long int &kfr, long int &kur, long int CleanupStatus )
{
    double logSI, PhaseAmount = 0., AmThExp, AmountThreshold = 0.;
    bool satLow = false;
    double YFcleaned, Yj, YjDiff, YjCleaned=0., MjuPrimal, MjuDual, MjuDiff;
    double CutoffDistortionMBR = 0.1 * pm.DHBM;
    bool KinConstrDC, KinConstrPh;
    bool aqLost = false;   // pa_IpmWaterLost: the aqueous phase lost its water
    bool limForced = false;
    bool MassBalanceViolation = false;
    bool NeedToImproveMassBalance = false;
    long int L1k, L1kZeroDCs, k, j, jb = 0, status,
        DCinserted = 0, DCremoved = 0, PHinserted = 0, PHremoved = 0;
    double MjuDiffCutoff = 1e-3; // InsValue;
    const BASE_PARAM *pa_p = base_param();
    if( pa_p->GAS > 1e-6 )
         MjuDiffCutoff = pa_p->GAS;
    AmThExp = abs( pa_p->PRD );
    if( noZero( AmThExp ) && AmThExp < 4.)
    {
        AmThExp = 4.;
    }
    AmountThreshold = pow(10.,-AmThExp);
    // pa_PsscCleanupBudget = 2: what the raises of this pass have taken from each IC so far.
    std::vector<double> clnUsed( (size_t)pm.N, 0. );
    std::vector<char> clnMark( (size_t)pm.L, 0 );   // the species whose raise is charged to that budget

    kfr = -1; kur = -1;
    if( !pm.K2 )
        for( j=0; j<pm.L; j++ )
        {                               // only after the first GEM run
            pm.GamFs[j]=pm.Gamma[j];    // storing a copy of the activity coefficients
        }
    for( j=0; j<pm.L; j++ )
        pm.XY[j]=pm.Y[j];    // Storing a copy of the new speciation vector

    PrimalChemicalPotentials( pm.F, pm.Y, pm.YF, pm.YFA );
    StabilityIndexes( ); // Calculation of phase stability criteria
    (pm.K2)++;

    // Native event trace (GEMS3K_NATIVE_TRACE_FILE): per pass and phase, the stability index,
    // the threshold it was compared against, the amount and the branch taken, with names.
    FILE* ntf = native_trace_file();
    const long int trPass = pm.K2;   // pass index, 1-based; native bails out after 5
    if( ntf )
        fprintf( ntf, "PSSC  pass=%ld enter FI=%ld cleanup=%ld DF=%.6e DFM=%.6e"
                      " DSM=%.6e DcMinM=%.6e AmountThreshold=%.6e MjuDiffCutoff=%.6e\n",
                 (long)trPass, (long)pm.FI, (long)CleanupStatus, pa_p->DF, pa_p->DFM,
                 pm.DSM, pm.DcMinM, AmountThreshold, MjuDiffCutoff );


    for(k=0;k<pm.FI;k++)
    {
       L1k = pm.L1[k]; // Number of components in the phase
       KinConstrPh = false;
       // Trace state for this phase (read independently of PhaseAmount/logSI, which are
       // assigned only after the kinetic-constraint check).
       const char* trAction = "KEEP";
       double trLogSI = pm.Falp[k], trAmount = pm.XF[k], trYbefore = 0.;
       if( ntf ) for(j=jb; j<jb+L1k; j++) trYbefore += pm.Y[j];
  /*
       if( pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL )
       {
           KinConstrDC = false;
           bool AllSC_Suppr = true;
           // Examining if surface species all have been suppressed to zero on this sorption phase
           switch( pm.DCC[j] )
           {
              case DC_SUR_GROUP:
              case DC_SSC_A0: case DC_SSC_A1: case DC_SSC_A2: case DC_SSC_A3: case DC_SSC_A4:
              case DC_WSC_A0: case DC_WSC_A1: case DC_WSC_A2: case DC_WSC_A3: case DC_WSC_A4:
              case DC_SUR_COMPLEX: case DC_SUR_IPAIR: case DC_IESC_A: case DC_IEWC_B:
                   ln_ax_dual -= lnFmol;
                   if( pm.DUL[j] > 0. )
                      AllSC_Suppr = false;

                  break;
              case DC_PEL_CARRIER: case DC_SUR_MINAL: case DC_SUR_CARRIER: // sorbent
                   // Detecting the DC having the non-trivial kinetic constraint
                   if( pm.DUL[j] < 1e6 ) // && Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
                      KinConstrDC = true;
                   if( pm.DLL[j] > 0.0 ) // && Yj <= ( pm.DLL[j] + pa->p.DKIN ) )
                      KinConstrDC = true;
                   break;
              default:
                   break; // error in DC class code
           }
           || KinConstrPh == true )
           goto NextPhase;  // Temporary workaround
       }
*/
 //      else
 //      { // Non - sorption phases
          for(j=jb; j<jb+L1k; j++)
          {  // Checking if a DC in phase is under kinetic control
//          Yj = pm.Y[j];
            KinConstrDC = false;
            // Detecting the DC having the non-trivial kinetic constraint
            if( pm.DUL[j] < 1e6 ) // && Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
               KinConstrDC = true;
            if( pm.DLL[j] > 0.0 ) // && Yj <= ( pm.DLL[j] + pa->p.DKIN ) )
               KinConstrDC = true;
            if( KinConstrDC == true ) // Bug fixed 21.07.2010 DK
               KinConstrPh = true;
          } //  j
 //      }
       // pa_PsscLimitBounds: a limit bounds the amount; it does not hold the phase out of the phase check. Not held out:
       // a phase whose every species can be above zero (upper limit above 0). A lower limit above 0 makes the phase present:
       // an absent one is inserted with at least that amount.
       limForced = false;   // an absent phase with a lower limit: insert it whatever its index
       bool limHeld = false;   // a phase below DSM whose species already hold their lower limits: kept as it is
       {
           if( pa_p->PsscLimitBounds > 0 && KinConstrPh && pm.PHC[k] != PH_SORPTION && pm.PHC[k] != PH_POLYEL )
           {
               bool canForm = true; double dllSum = 0.;
               for( long int jj = jb; jj < jb + L1k; jj++ )
               {
                   if( !( pm.DUL[jj] > pm.DLL[jj] ) && !( pm.DLL[jj] > 0. ) ) canForm = false;   // held at zero
                   if( pm.DLL[jj] > 0. ) dllSum += pm.DLL[jj];
               }
               if( canForm )
               {
                   KinConstrPh = false;
                   bool belowLim = false;   // a phase whose species already hold their lower limits needs no insertion
                   for( long int jj = jb; jj < jb + L1k && !belowLim; jj++ )
                       if( pm.DLL[jj] > 0. && pm.Y[jj] < pm.DLL[jj] * ( 1. - 1e-9 ) ) belowLim = true;
                   limForced = dllSum > 0. && pm.XF[k] < pm.DSM && belowLim;
                   limHeld = dllSum > 0. && pm.XF[k] < pm.DSM && !belowLim;
                   if( pm.XF[k] < pm.DSM && ( limForced || pm.Falp[k] >= pa_p->DF ) )
                   {
                       native_trace_decide( "psscbounds phase=%s forced=%d logSI=%.3e", char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ).c_str(),
                                            limForced ? 1 : 0, pm.Falp[k] );
                       ipm_logger->debug( "Phase check: {} has limits; it is inserted within them", char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ) );
                   }
               }
           }
       }
       PhaseAmount = pm.XF[k];
       logSI = pm.Falp[k];
       // A species held up by its lower limit has almost no dual mole fraction, so the index of its phase is too low and a
       // good phase looks unstable. Such a species counts with at least the mole fraction of its lower limit.
       if( !KinConstrPh && logSI < 0. && pm.YF[k] >= pm.DSM )
       {
           double sum = 0.;
           bool held = false;
           for( j=jb; j<jb+L1k; j++ )
           {
               const double xLow = pm.DLL[j] > 0. ? std::min( pm.DLL[j], pm.Y[j] ) / pm.YF[k] : 0.;
               if( xLow > pm.EMU[j] ) held = true;
               sum += std::max( pm.EMU[j], xLow );
           }
           if( held && sum > 0. )
           {
               const double logHeld = std::min( log10( sum ), 0. );
               if( logSI <= -pa_p->DFM && logHeld > -pa_p->DFM )
                   native_trace_decide( "heldindex phase=%s logSI=%.6e corrected=%.6e",
                                        char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ).c_str(), logSI, logHeld );
               logSI = std::max( logSI, logHeld );
           }
       }
       // pa_IpmWaterLost: the aqueous phase with less water than the solver's own minimum is lost if
       // liquid water would form: allowed (upper limit above 0) and mu(H2O) from the dual above its G0 by more than pa_GAS.
       // Its own index cannot tell: a cold start writes -1 for an empty mixture, and a trace amount gives a rough value.
       {
           const long int w = pm.LO;
           aqLost = false;
           if( pa_p->IpmWaterLost > 0 && pm.PHC[k] == PH_AQUEL && pm.XFA && k < pm.FIs && pm.XFA[k] < pm.XwMinM
               && w >= jb && w < jb + L1k && pm.DUL[w] > 0. )
           {
               double mu = 0.;
               for( long int i = 0; i < pm.N; i++ ) mu += pm.U[i] * pm.A[i + w*pm.N];
               const double excess = mu - ( pm.G0[w] + ( pm.fDQF ? pm.fDQF[w] : 0. ) );
               aqLost = excess > pa_p->GAS;
               native_trace_decide( "waterlost water=%.3e min=%.3e excess=%.3e logSI=%.3e lost=%d", pm.XFA[k], pm.XwMinM,
                                    excess, logSI, aqLost ? 1 : 0 );
               if( aqLost )
                   ipm_logger->debug( "Phase check: the aqueous phase lost its water, but liquid water would form; it is put back" );
               if( aqLost && logSI < pa_p->DF ) logSI = pa_p->DF;   // enter the insertion case below
           }
       }
       // a limit on an unrelated member (e.g. a switched-off solute) does not hold back the recovery of lost water
       if( pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL
               || ( KinConstrPh == true && !aqLost ) )
       {
           trAction = KinConstrPh ? "SKIP_KINCONSTR" : "SKIP_SORPTION";
           goto NextPhase;  // Temporary workaround
       }

       if( limHeld )
       {   // pa_PsscLimitBounds: already at its lower limits - neither zeroed nor inserted again
          trAction = "AT_LIMITS";
          goto NextPhase;
       }
       if( limForced && logSI < pa_p->DF ) logSI = pa_p->DF;   // pa_PsscLimitBounds: forced by its lower limit, never zeroed
       if( logSI > -pa_p->DFM && logSI < pa_p->DF && PhaseAmount < pm.DSM )
       {  // Phase is stable and present in zero or less than DS amount - zeroing off
          bool RemFlagDC = false;
          for(j=jb; j<jb+L1k; j++)
          {
             if( noZero( pm.Y[j] ) )
             {
                DCremoved++; RemFlagDC = true;
             }
             pm.Y[j] = 0.;
          }
          if( RemFlagDC == true )
             PHremoved++;
          trAction = "ZERO_NEGLIGIBLE";   // stable, but present below DSM
          goto NextPhase;
       }
       if( logSI >= pa_p->DF )  // 2 - INSERTION CASE
       {  // this phase is stable or over-stable
           if( PhaseAmount < pm.DSM || aqLost ) // pm.DFYsM );
           {  // phase appears to be lost - insertion of all components of the phase.
              // Feasibility check first: pm.DFYsM (= pa_DFYs) is a fixed amount, so for a
              // phase whose limiting IC the system barely contains, the insertion would
              // demand more of that element than exists. Both quantities are in the
              // internally rescaled frame, so they are directly comparable.
               const double insCap = ( L1k > 1 ) ? -1. : PhaseInsertionCeiling( jb );
               double insAmt      = pm.DFYsM;   // MAJOR phase: the fixed pa_DFYs, unchanged
               bool   budgetSized = false;
               if( insCap >= 0. && insCap < pm.DFYsM )
               {   // Trace phase: the bulk composition cannot supply the fixed pa_DFYs.
                   // Insert what the element budget allows, once per solve
                   // (insBudgetTried); if it is lost again it is skipped from then on.
                   const size_t kk = static_cast<size_t>( k );
                   if( insCap <= 0. || kk >= insBudgetTried.size() || insBudgetTried[kk] )
                   {   // nothing at all to give it, or it has already had its attempt
                       trAction = "SKIP_INFEASIBLE";
                       goto NextPhase;
                   }
                   insBudgetTried[kk] = 1;
                   insAmt      = insCap;
                   budgetSized = true;
               }
               if( L1k > 1 )
                  DC_RaiseZeroedOff( jb, jb+L1k, k );
               // a gas or fluid mixture keeps the seeds of all its members; a pure phase and a condensed mixture
               // get the insertion amount on the first member
               if( L1k == 1 || !( pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_PLASMA || pm.PHC[k] == PH_FLUID ) )
                  pm.Y[jb] = insAmt; // pa_DFYs for a major phase, the composition ceiling for a trace one
               // pa_PsscLimitBounds: every species of the inserted phase within its limits
               if( pa_p->PsscLimitBounds > 0 )
                  for( long int jj = jb; jj < jb + L1k; jj++ )
                  {   if( pm.DUL[jj] < 1e6 && pm.Y[jj] > 0.5 * pm.DUL[jj] ) pm.Y[jj] = 0.5 * pm.DUL[jj];
                      if( pm.DLL[jj] > 0. && pm.Y[jj] < pm.DLL[jj] ) pm.Y[jj] = pm.DLL[jj]; }
               // pa_IpmWaterLost: the recovered aqueous phase keeps every member within its limits, also without
               // pa_PsscLimitBounds, so a switched-off solute (upper limit 0) stays at 0
               else if( aqLost )
                  for( long int jj = jb; jj < jb + L1k; jj++ )
                  {   if( pm.Y[jj] > pm.DUL[jj] ) pm.Y[jj] = std::max( pm.DUL[jj], 0. );
                      if( pm.DLL[jj] > 0. && pm.Y[jj] < pm.DLL[jj] ) pm.Y[jj] = pm.DLL[jj]; }
               DCinserted += L1k;
               PHinserted++;
               kfr = k;
               MassBalanceViolation = true;
               trAction = budgetSized ? "INSERT_BUDGET" : "INSERT";
               if( (size_t)k < pssInserted.size() ) pssInserted[(size_t)k] = 1;
           } // otherwise (if present), the phase is cleaned up
           else trAction = "STABLE_PRESENT";
           goto NextPhase;
       }
       // pa_SatTest: a solid that phase selection inserted in this call at an intermediate state, and that the final
       // state does not need (logSI below -SatTest), is removed again - once, so that it cannot cycle. Not on the last pass,
       // which has no pass left to settle the removal.
       satLow = pm.K2 < 6 && pa_p->SatTest > 0. && ( pm.PHC[k] == PH_SINCOND || pm.PHC[k] == PH_SINDIS ) && PhaseAmount >= pm.DcMinM
                && logSI <= -pa_p->SatTest && logSI > -pa_p->DFM && (size_t)k < pssInserted.size()
                && pssInserted[(size_t)k] && !pssUndone[(size_t)k];
       if( satLow ) pssUndone[(size_t)k] = 1;
       if( satLow )
           native_trace_decide( "sattest remove phase=%s logSI=%.3e amount=%.6e", char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ).c_str(),
                                logSI, PhaseAmount );
       if( logSI <= -pa_p->DFM || satLow )  // 3 - ELIMINATION CASE
       {
//         bool Incomplete = false;
          if( PhaseAmount >= pm.DcMinM )
          {  // this phase is present - checking elimination if unstable
             kur = k;
             // a species is reduced only down to its lower limit; a phase with a lower limit above zero stays at its limits
             bool limHeld = false;
             double removed = 0.;   // amount actually taken out; a phase held at its lower limits loses only the excess
             for(j=jb; j<jb+L1k; j++)
             {
                const double floorJ = pm.DLL[j] > 0. ? pm.DLL[j] : 0.;
                if( floorJ > 0. ) limHeld = true;
                if( pm.Y[j] >= pm.DcMinM && floorJ == 0. )
                    DCremoved++;
                removed += std::max( pm.Y[j] - floorJ, 0. );
                pm.Y[j] = floorJ;
             }
             if( ( limHeld ? removed : PhaseAmount ) > AmountThreshold )   // too much taken out - the mass balance may break
                MassBalanceViolation = true;
             if( !limHeld )
                PHremoved++;
             trAction = limHeld ? "REDUCE_TO_LIMITS" : ( ( PhaseAmount <= AmountThreshold ) ? "ELIMINATE" : "ELIMINATE_MBVIOL" );
          }
          else trAction = "UNSTABLE_ABSENT";
          goto NextPhase;
       }
     NextPhase:
       if( ntf )
       {
           double trYafter = 0.; long int trNzero = 0;
           for(j=jb; j<jb+L1k; j++)
           {   trYafter += pm.Y[j];
               if( pm.Y[j] == 0. ) trNzero++;
           }
           fprintf( ntf, "PSSC  pass=%ld phase k=%ld %-20s L1=%ld logSI=%+.6e"
                         " amount=%.6e Ybefore=%.6e Yafter=%.6e nzeroDC=%ld action=%s\n",
                    (long)trPass, (long)k, char_array_to_string(pm.SF[k],MAXPHNAME+MAXSYMB).c_str(),
                    (long)L1k, trLogSI, trAmount, trYbefore, trYafter, (long)trNzero, trAction );
       }
       jb+=pm.L1[k];
   } // k
   // First loop over phases finished

   // Speciation Cleanup mode (PRD: amount threshold exponent)
   if( CleanupStatus && pa_p->PRD ) // && MassBalanceViolation == false ) temporarily disabled DK 13.04.2012
   {  //  not done if insertion or elimination of some phases requires another IPM loop
     jb = 0;
     for(k=0;k<pm.FI;k++)  // Speciation Cleanup loop on phases
     {
       L1k = pm.L1[k]; // Number of components in the phase
       KinConstrPh = false;
       YFcleaned = 0.0;
       double trYbeforeC = 0.; long int trNzeroBeforeC = 0;
       if( ntf ) for(j=jb; j<jb+L1k; j++)
       {   trYbeforeC += pm.Y[j];
           if( pm.Y[j] == 0. ) trNzeroBeforeC++;
       }
       for(j=jb; j<jb+L1k; j++)
       {  // Checking if a DC in phase is under kinetic control
          Yj = pm.Y[j];
          KinConstrDC = false;
          // Detecting the DC having the non-trivial kinetic constraint
          if( pm.DUL[j] < 1e6 ) // && Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
          {
              if( Yj >= pm.DUL[j] )
                  // Fixing a very small component constrained from above
                  pm.Y[j] = pm.DUL[j];
              KinConstrDC = true;
          }
          if( pm.DLL[j] >= 0 ) // && Yj <= ( pm.DLL[j] + pa->p.DKIN ) )
          {
              if( Yj < pm.DLL[j] )
              // Fixing a small component constrained from below
                 pm.Y[j] = pm.DLL[j];
              KinConstrDC = true;
          }
          if( KinConstrDC == true )
          {
             YjDiff = fabs( pm.Y[j] -Yj );
             if( YjDiff > CutoffDistortionMBR )
                  NeedToImproveMassBalance = true;
             if( YjDiff > AmountThreshold )
                  MassBalanceViolation = true;
             KinConstrPh = true;
          }
          YFcleaned += pm.Y[j];  // Added by DK 27.08.2012
       } //  j
       if( approximatelyZero( YFcleaned ) )     // No cleanup in the eliminated phase!
          goto NextPhaseC;       // Added by DK 27.08.2012
       PhaseAmount = pm.XF[k];                           // bugfix 04.04.2011 DK
       logSI = pm.Falp[k];  // phase stability criterion
       if( !KinConstrPh && ( logSI >= pa_p->DF || logSI <= -pa_p->DFM ) // DK 13.04.2012
           && !(( pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL) && PhaseAmount < pm.DSM ))
           goto NextPhaseC;  // Already done in previous part
//       PhaseAmount = pm.XF[k];                         // bugfix 04.04.2011 DK
       if( /* logSI > -pa->p.DFM && */ PhaseAmount >= pm.DSM )
       { // Cleaning up a phase which is present in mass balance
          //bool Degenerated = false;
          L1kZeroDCs = 0;
          for(j=jb; j<jb+L1k; j++)
          {
            Yj = YjCleaned = pm.Y[j];
            if( ( pm.DUL[j] < 1e6 && essentiallyEqual( Yj, pm.DUL[j] ) )
                 || ( pm.DLL[j] > 0 && essentiallyEqual( Yj, pm.DLL[j]) ) )
                 continue; // metastability-controlled DCs were already fixed
            if( Yj >= pm.DcMinM )
            {  // we check here in the Ls set only, except metastability constraints
               if( ( pm.DUL[j] < 1e6 && Yj > pm.DUL[j] - pa_p->DKIN )
                  || ( pm.DLL[j] > 0 && Yj < pm.DLL[j] + pa_p->DKIN ) )
                  continue; // we don't clean xDC sitting close to metast. constraints
               MjuPrimal = pm.F[j];   // normalized
               MjuDual = pm.Fx[j];    // /pmp->RT; Fixed DK 12.03.2012
               MjuDiff = MjuPrimal - MjuDual;
               if( fabs( MjuDiff ) > MjuDiffCutoff )
               {
                   if(MjuDiff < -608.) {
                       gems_logger->debug("Overflow guard: species {} (#{}): the exponent argument {:.3e} is outside the safe range of exp() and is limited to -608 (so exp() of it stays a finite, representable number)", char_array_to_string(pm.SM[j],MAXDCNAME), j, MjuDiff);
                       MjuDiff = -608.;
                   }
                   else if(MjuDiff > 609.) {
                       gems_logger->debug("Overflow guard: species {} (#{}): the exponent argument {:.3e} is outside the safe range of exp() and is limited to 609 (so exp() of it stays a finite, representable number)", char_array_to_string(pm.SM[j],MAXDCNAME), j, MjuDiff);
                       MjuDiff = 609.;
                   }
                  YjCleaned = Yj / exp( MjuDiff ); // also applies to a DC in a solution phase
                  if( L1k == 1 )
                  {  // Pure phase
                      // Not applied to a composition-limited phase: when the phase's own
                      // composition ceiling is below AmountThreshold, the absolute test carries
                      // no information (every attainable amount is "small"), and the
                      // dual-derived YjCleaned is kept. A phase the system can supply
                      // AmountThreshold of keeps the original behaviour. L1k == 1, so j == jb.
                      const double clnCap = PhaseInsertionCeiling( j );
                      const bool compLimited = ( clnCap >= 0. && clnCap < AmountThreshold );
                      if( logSI <= -0.4343*MjuDiffCutoff && YjCleaned < AmountThreshold
                          && !compLimited )
                          YjCleaned = 0.;
                      else if( compLimited && logSI <= -0.4343*MjuDiffCutoff
                               && YjCleaned < AmountThreshold )
                          native_trace_decide( "cleanupzero skipped phase=%s logSI=%.6e"
                                               " amount=%.6e cap=%.6e threshold=%.6e",
                                               char_array_to_string( pm.SF[k], MAXPHNAME+MAXSYMB ).c_str(),
                                               logSI, YjCleaned, clnCap, AmountThreshold );
                      if( logSI >= pa_p->DF && YjCleaned < pm.DFYsM )
                      {   // over-stable phase in too small amount - insertion and next IPM loop (experimental)
                          //
                          // Not applied to a composition-limited phase (one whose ceiling is
                          // below pm.DFYsM): there the fixed floor would undo the budget-sized
                          // insertion above and keep re-firing every pass. A major phase keeps
                          // the original behaviour. L1k == 1 here, so j == jb.
                          const double clnCap = PhaseInsertionCeiling( j );
                          if( !( clnCap >= 0. && clnCap < pm.DFYsM ) )
                          {
                              YjCleaned = pm.DFYsM;
                              kfr = k;
                              MassBalanceViolation = true;
                          }
                      }
                  }
               }
             }
             else if( !(pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL)  )
             {  // component has been zeroed off - primal chemical potential not defined
                  if( L1k == 1 )
                     continue; // L1kZeroDCs++; No way to improve for pure substance
                  else  // possibly lost DC in a solution phase (only estimated mole fraction available)
                     YjCleaned = pm.EMU[j]*pm.YF[k]; // does not work for adsorption yet
                  // pa_PsscCleanupBudget: a zeroed species is raised to at most what the bulk can supply.
                  if( pa_p->PsscCleanupBudget == 1 && L1k > 1 )
                  {   const double cap = PhaseInsertionCeiling( j );
                      if( cap >= 0. && YjCleaned > cap )
                      {   native_trace_decide( "cleanupraise capped species=%s raise=%.6e cap=%.6e",
                                               char_array_to_string( pm.SM[j], MAXDCNAME ).c_str(), YjCleaned, cap );
                          YjCleaned = cap; } }
                  // Mode 2: no raise when the estimated mole fraction is above 1 (then it is not a mole fraction),
                  // and the raises of one pass share the amount of each IC instead of each taking all of it.
                  if( pa_p->PsscCleanupBudget >= 2 && L1k > 1 )
                  {   if( !( pm.EMU[j] <= 1. ) )
                      {   native_trace_decide( "cleanupraise skipped species=%s emu=%.6e",
                                               char_array_to_string( pm.SM[j], MAXDCNAME ).c_str(), pm.EMU[j] );
                          if( pm.PHC[k] == PH_AQUEL ) zeroedAsksMore_ = true;   // TraceGrowthCheck() looks at the answer
                          YjCleaned = 0.; }
                      else
                      {   double cap = -1.;
                          for( long int i = 0; i < pm.N - pm.E; i++ )
                          {   const double a = pm.A[ i + j*pm.N ];
                              if( a > 0. ) { const double c = std::max( 0., pm.B[i] - clnUsed[(size_t)i] ) / a;
                                             if( cap < 0. || c < cap ) cap = c; } }
                          if( cap >= 0. && YjCleaned > cap )
                          {   native_trace_decide( "cleanupraise capped species=%s raise=%.6e cap=%.6e shared=1",
                                                   char_array_to_string( pm.SM[j], MAXDCNAME ).c_str(), YjCleaned, cap );
                              YjCleaned = cap; }
                          clnMark[(size_t)j] = 1; } }
             }
             // the corrected amount stays within the limits of the species
             if( pm.DLL[j] > 0. && YjCleaned < pm.DLL[j] )
             {
                 native_trace_decide( "cleanuplimit species=%s corrected=%.6e limit=%.6e",
                                      char_array_to_string( pm.SM[j], MAXDCNAME ).c_str(), YjCleaned, pm.DLL[j] );
                 YjCleaned = pm.DLL[j];
             }
             else if( pm.DUL[j] < 1e6 && YjCleaned > pm.DUL[j] )
                 YjCleaned = pm.DUL[j];
             YjDiff = YjCleaned - Yj;
             if( fabs( YjDiff ) > CutoffDistortionMBR )
             {
                    NeedToImproveMassBalance = true;
                    if( fabs( YjDiff ) > AmountThreshold )
                    {   // Correction was too large - next IPM loop required
                       kur = k;
                       MassBalanceViolation = true;
                      // Provisional: only correction up to the amount threshold
                       if( YjDiff > 0. )
                          pm.Y[j] += AmountThreshold;
                       else
                          pm.Y[j] -= AmountThreshold;
                    }
                    else {  // Reasonable correction - no balance violation expected
                      pm.Y[j] = YjCleaned;
                    }
              }
              else {  // Correction that does not affect the mass balance at all
                  pm.Y[j] = YjCleaned;
              }
              if( pm.Y[j] < pm.DcMinM )
              {  // Corrected amount is too small - DC amount is zeroed off
                  pm.Y[j] = 0.;
                  DCremoved++;
                  L1kZeroDCs++;
              }
              // The budget is charged with the increase actually applied, after the amount threshold and the cutoff.
              if( clnMark[(size_t)j] && pm.Y[j] > Yj )
                  for( long int i = 0; i < pm.N - pm.E; i++ )
                  {   const double a = pm.A[ i + j*pm.N ];
                      if( a > 0. ) clnUsed[(size_t)i] += a * ( pm.Y[j] - Yj ); }

        }  // for j
        if( L1k - L1kZeroDCs <= 1 && L1k > 1 )
        {
           if( L1k - L1kZeroDCs )
              ; //Degenerated = true;
           else
              PHremoved++;
           NeedToImproveMassBalance = true;
        }
        if( L1k - L1kZeroDCs == 0 && L1k == 1 )
        {
           PHremoved++;
           NeedToImproveMassBalance = true;
        }
//        goto NextPhaseC;
     }
     NextPhaseC:
       // Only phases the speciation cleanup actually changed are logged.
       if( ntf )
       {
           double trYafterC = 0.; long int trNzeroAfterC = 0;
           for(j=jb; j<jb+L1k; j++)
           {   trYafterC += pm.Y[j];
               if( pm.Y[j] == 0. ) trNzeroAfterC++;
           }
           if( trNzeroAfterC != trNzeroBeforeC || trYafterC != trYbeforeC )
           {
               fprintf( ntf, "PSSCC pass=%ld phase k=%ld %-20s L1=%ld logSI=%+.6e"
                             " Ybefore=%.6e Yafter=%.6e newZeroDC=%ld\n",
                        (long)trPass, (long)k, char_array_to_string(pm.SF[k],MAXPHNAME+MAXSYMB).c_str(),
                        (long)L1k, pm.Falp[k], trYbeforeC, trYafterC,
                        (long)(trNzeroAfterC - trNzeroBeforeC) );
           }
       }
       jb+=pm.L1[k];
   } // k
}

    // pa_PsscCleanupBudget = 3: a present pure phase that stays oversaturated, limited by a trace IC that is dilute in every
    // solution phase, is brought to saturation. The dissolved species of that IC are scaled down as if only the potential
    // of that IC changed, and the freed amount goes into the phase. The balance repair after this step fixes the other ICs.
    // The potentials before the fill are kept, so that a rejected pass can restore them with the amounts.
    std::vector<double> fillU, fillFalp;
    if( CleanupStatus && pa_p->PRD && pa_p->PsscCleanupBudget >= 3 )
    {
        const long int Zlim = pm.N - pm.E;
        std::vector<long int> phOf( (size_t)pm.L );
        std::vector<double> phY( (size_t)pm.FI, 0. );
        {   long int j0 = 0;
            for( long int k0 = 0; k0 < pm.FI; j0 += pm.L1[k0], k0++ )
                for( long int q = j0; q < j0 + pm.L1[k0]; q++ ) phOf[(size_t)q] = k0; }
        long int jf = 0;
        for( long int kf = 0; kf < pm.FI; jf += pm.L1[kf], kf++ )
        {
            if( pm.L1[kf] != 1 || !( pm.Falp[kf] >= pa_p->DF ) || !( pm.XF[kf] >= pm.DSM ) || !( pm.Y[jf] > 0. ) )
                continue;
            if( pm.DUL[jf] < 1e6 || pm.DLL[jf] > 0. )
                continue;
            long int il = -1;
            double cap = -1.;
            for( long int i = 0; i < Zlim; i++ )
            {   const double a = pm.A[i + jf*pm.N];
                if( a > 0. && ( cap < 0. || pm.B[i] / a < cap ) ) { cap = pm.B[i] / a; il = i; } }
            if( il < 0 || !( cap < AmountThreshold ) )
                continue;
            const double aS = pm.A[il + jf*pm.N];
            // Every other holder of the IC must be a dilute species of a solution phase without constraints.
            std::vector<double> inPh( (size_t)pm.FI, 0. );
            bool ok = true;
            for( long int j = 0; j < pm.L && ok; j++ )
            {   const double a = pm.A[il + j*pm.N];
                if( j == jf || a == 0. || !( pm.Y[j] > 0. ) ) continue;
                const long int kj = phOf[(size_t)j];
                ok = a > 0. && pm.L1[kj] > 1 && pm.PHC[kj] != PH_SORPTION && pm.PHC[kj] != PH_POLYEL
                     && !( pm.DUL[j] < 1e6 ) && !( pm.DLL[j] > 0. );
                inPh[(size_t)kj] += pm.Y[j]; }
            // the phase totals from the current amounts: an earlier fill has already lowered some of them
            std::fill( phY.begin(), phY.end(), 0. );
            for( long int q = 0; q < pm.L; q++ ) phY[(size_t)phOf[(size_t)q]] += pm.Y[q];
            for( long int k0 = 0; k0 < pm.FI && ok; k0++ )
                ok = !( inPh[(size_t)k0] > 1e-6 * phY[(size_t)k0] );
            if( !ok )
                continue;
            double freed = 0.;
            for( long int j = 0; j < pm.L; j++ )
            {   const double a = pm.A[il + j*pm.N];
                if( j == jf || a == 0. || !( pm.Y[j] > 0. ) ) continue;
                const double y = pm.Y[j] * exp( -lg_to_ln * pm.Falp[kf] * a / aS );
                freed += a * ( pm.Y[j] - y );
                pm.Y[j] = y; }
            const double before = pm.Y[jf], dlg = pm.Falp[kf] / aS;
            pm.Y[jf] = std::min( pm.Y[jf] + freed / aS, cap );
            if( fillU.empty() )
            {   fillU.assign( pm.U, pm.U + pm.N );
                fillFalp.assign( pm.Falp, pm.Falp + pm.FI ); }
            // The potential of the IC moves by the same step, and so does the saturation index of each pure phase with it.
            pm.U[il] -= lg_to_ln * dlg;
            {   long int j0 = 0;
                for( long int k0 = 0; k0 < pm.FI; j0 += pm.L1[k0], k0++ )
                    if( pm.L1[k0] == 1 ) pm.Falp[k0] -= pm.A[il + j0*pm.N] * dlg; }
            NeedToImproveMassBalance = true;
            native_trace_decide( "psscfilltrace phase=%s ic=%s logSI=%.6e from=%.6e to=%.6e",
                                 char_array_to_string( pm.SF[kf], MAXPHNAME+MAXSYMB ).c_str(),
                                 char_array_to_string( pm.SB[il], MAXICNAME ).c_str(), dlg * aS, before, pm.Y[jf] );
        }
    }

    STEP_POINT("PSSC()");

// Analysis of phase selection and cleanup status
// PZ    // Indicator of PhaseSelection() status (since r1594):
//            0 untouched, 1 phase(s) inserted, 2 insertion done after 5 major IPM loops
// W1     // Indicator of SpeciationCleanup() status (since r1594) 0 untouched,
//           -1 phase(s) removed, 1 some DCs inserted
// K2     // Number of IPM loops performed ( >1 up to 3 because of PhaseSelection() )
    status = 1L;
    CleanupStatus = 0;
    if( !PHinserted )
    {  // No phases were inserted back to mass balance - only cleanup
       status = 1L;
       if( DCinserted )
       {  // some DC in multicomponent phases were restored
          CleanupStatus = 1L;
       }
       else if( NeedToImproveMassBalance )
       {
          CleanupStatus = -1L;
       }
       if( MassBalanceViolation )
       {
           if( pm.K2 < 6 )
              status = 0L;  // attempt will be done to improve by doing one more IPM loop
           else
              status = -1L;  // five loops done, violation persistent - bail out
       }
       if( PHremoved || DCremoved )
           CleanupStatus = -1L;
    }
    else { // phases were inserted - go to another IPM loop
       if( pm.K2 < 6 )
          status = 0L;
       else
          status = -1L;
    }
    if( status == -1L )
    {  // changes in Y vector are not accepted - restore (too many IPM loops)
       for(j=0;j<pm.L;j++)
          pm.Y[j]=pm.XY[j];
       if( !fillU.empty() )
       {   std::copy( fillU.begin(), fillU.end(), pm.U );
           std::copy( fillFalp.begin(), fillFalp.end(), pm.Falp ); }
    }
    ipm_logger->debug("CleanupStatus= {}", CleanupStatus);
    if( ntf )
    {
        // status: 1 = final and consistent; 0 = phases changed, another IPM loop; -1 = still
        // inconsistent after 5 loops, and the Y changes are discarded (restored from pm.XY).
        long int trNzeroTotal = 0;
        for( long int jj = 0; jj < pm.L; jj++ )
            if( pm.Y[jj] == 0. ) trNzeroTotal++;
        fprintf( ntf, "PSSC  pass=%ld exit status=%ld cleanupStatus=%ld PHins=%ld PHrem=%ld"
                      " DCins=%ld DCrem=%ld kfr=%ld kur=%ld MBviol=%d needMB=%d"
                      " zeroDCnow=%ld of %ld reverted=%d\n",
                 (long)trPass, (long)status, (long)CleanupStatus, (long)PHinserted,
                 (long)PHremoved, (long)DCinserted, (long)DCremoved, (long)kfr, (long)kur,
                 (int)MassBalanceViolation, (int)NeedToImproveMassBalance,
                 (long)trNzeroTotal, (long)pm.L, (int)( status == -1L ) );
        fflush( ntf );
    }
    return status;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of (logarithmic) stability indexes logSI for all phases
//
void TMultiBase::StabilityIndexes( void )
{
    long int L1k, k, j, jb = 0;
    double ln_ax_dual, gamma_primal, x_estimate, StabIndex, logSI;
    double lnFmol = log( H2O_mol_to_kg );  // may not work with mixed-solvent electrolyte
    double lnPc = 0., Xw = 1., lnXw = 0., lnFugPur=0., YFk;
    bool fRestore; char sModPT = SM_UNDEF;
    double lnSIpure = 0.;
    std::vector<long int> rough;   // absent mixtures with an index made without activity coefficients

    if( pm.P > 1e-29 )
       lnPc = log( pm.P );
    if( pm.PHC[0] == PH_AQUEL && pm.YFA[0] >= pm.XwMinM  ) // number of moles of solvent
    {
        Xw = pm.YFA[0] / pm.YF[0];
        lnXw = log( Xw );
    }
    jb=0;
    for(k=0;k<pm.FI;k++)
    {
       L1k = pm.L1[k]; // Number of components in the phase
       YFk = pm.YF[k];
       StabIndex = 0.;
       fRestore = false;
       for(j=jb; j<jb+L1k; j++)
       {  // calculation for all components in all phases
          gamma_primal = pm.Gamma[j];  // primal (external) activity coefficient
if( YFk <= pm.DSM )
{
    if( !pm.K2 && !essentiallyEqual( gamma_primal, 1.0) ) // can insert because gamma is available
       fRestore = true;
    if( pm.K2 && !essentiallyEqual(pm.GamFs[j], 1.0) && essentiallyEqual(pm.Gamma[j], 1.0) )
    {
       // taking saved gamma if the phase was removed; PhaseSelect() (pa_PC 1) saves ln gamma
       gamma_primal = base_param()->PC < 2 ? exp( pm.GamFs[j] ) : pm.GamFs[j];
       fRestore = true;
    }
    if( L1k > 1 && pm.sMod )
        sModPT =  pm.sMod[k][SPHAS_TYP];
    if( sModPT == SM_IDEAL )
       fRestore = true; // can always insert a simple ideal solution phase
}
else fRestore = true;
          if( gamma_primal < 1e-33 || gamma_primal > 1e33 )
              gamma_primal = 1.;

          ln_ax_dual = lg_to_ln * pm.Y_la[j];  // DualTh activity
          const double ln_ax_exact = ln_ax_dual;   // no floor: a pure phase takes its index from it directly
          if( ln_ax_dual < -214.0 )
              ln_ax_dual = -214.0;
          lnFugPur = pm.fDQF[j];  // Pure gas fugacity or end-member DQF parameter

          switch( pm.DCC[j] ) // choice of corrections for estimated mole fractions
          {
             case DC_AQ_ELECTRON: case DC_AQ_PROTON:  case DC_AQ_SPECIES: case DC_AQ_SURCOMP:
                  ln_ax_dual -= lnFmol - lnXw;
                  break;
             case DC_AQ_SOLVENT: case DC_AQ_SOLVCOM:
                  break;
             case DC_GAS_COMP: case DC_GAS_H2O:  case DC_GAS_CO2: case DC_GAS_H2: case DC_GAS_N2:
                  ln_ax_dual -= lnPc;
                  ln_ax_dual -= lnFugPur;
                  break;
             case DC_SCP_CONDEN: case DC_SOL_IDEAL: case DC_SOL_MINOR: case DC_SOL_MAJOR:
             case DC_SOL_MINDEP: case DC_SOL_MAJDEP: case DC_SCM_SPECIES:
                  ln_ax_dual -= lnFugPur;
                  break;
             case DC_SUR_GROUP:
                  ln_ax_dual -= lnFmol;   // maybe more correction is needed for surface species
                  break;
             case DC_SSC_A0: case DC_SSC_A1: case DC_SSC_A2: case DC_SSC_A3: case DC_SSC_A4:
             case DC_WSC_A0: case DC_WSC_A1: case DC_WSC_A2: case DC_WSC_A3: case DC_WSC_A4:
             case DC_SUR_COMPLEX: case DC_SUR_IPAIR: case DC_IESC_A: case DC_IEWC_B:
                  ln_ax_dual -= lnFmol;
  //                gamma_primal = exp( pm.F0[j] );
                 break;
             case DC_PEL_CARRIER: case DC_SUR_MINAL: case DC_SUR_CARRIER: // sorbent
                  ln_ax_dual -= lnFugPur;
  //                gamma_primal = exp( pm.F0[j] );
                  break;
             default:
                  break; // error in DC class code
          }

          if( ln_ax_dual < -608.) {
              gems_logger->debug("Overflow guard: species {} (#{}): the exponent argument {:.3e} is outside the safe range of exp() and is limited to -608 (so exp() of it stays a finite, representable number)", char_array_to_string(pm.SM[j],MAXDCNAME), j, ln_ax_dual);
              ln_ax_dual = -608.;
          }
          else if(ln_ax_dual > 609.) {
              gems_logger->debug("Overflow guard: species {} (#{}): the exponent argument {:.3e} is outside the safe range of exp() and is limited to 609 (so exp() of it stays a finite, representable number)", char_array_to_string(pm.SM[j],MAXDCNAME), j, ln_ax_dual);
              ln_ax_dual = 609.;
          }
          /* For IEEE-compatible type double, overflow is guaranteed if 709.8 < arg, and underflow is guaranteed if arg < -708.4
          if( ln_ax_dual < -708.4 || ln_ax_dual >  709.8 ) {
              Error( "E14IPM: StabilityIndexes():",
                     std::string("For double overflow or underflow is guaranteed exp(")+std::to_string(ln_ax_dual)+").");
          }*/
          x_estimate = exp( ln_ax_dual )/ gamma_primal;   // estimate of DC concentration
          if( L1k == 1 )   // the exact log10 index of a pure phase, also below the floor of exp() above
              lnSIpure = ln_ax_exact + ( ln_ax_dual - std::max( ln_ax_exact, -214.0 ) ) - log( gamma_primal );
          StabIndex += x_estimate;  // Increment to stability index
          pm.NMU[j] = log( x_estimate );  // may be used for something more constructive
          pm.EMU[j] = x_estimate;         // stored the estimated mole fraction of phase component
       }  // for j
       logSI = ( L1k == 1 ) ? lnSIpure / log( 10. ) : log10( StabIndex );
       if( fabs( logSI ) < log10( pm.DSM ) )
           logSI = 0.;
       pm.Falp[k] = logSI; // NormDoubleRound( logSI, 3 );
       // Cold start only: an absent mixture with no activity coefficients of its own is not
       // inserted on a rough guess. A warm start keeps the real index, so it can come back.
       if( L1k > 1 && fRestore == false && YFk < pm.DSM && !pm.pNP )
           pm.Falp[k] = -1.; // provisional - to indicate impossibility to restore
       else if( L1k > 1 && fRestore == false && YFk < pm.DSM && logSI >= base_param()->DF )
           rough.push_back( k );
       jb += pm.L1[k];
    }  // for k
    for( long int kr : rough )
        pm.Falp[kr] = CheckedAbsentIndex( kr, pm.Falp[kr] );
}

/// Warm start: an absent mixture has no activity coefficients of its own, so its index is made as for an ideal mixture.
/// Before such an index inserts the phase, the model of the phase is asked. If the phase is not stable by its model, that
/// index counts. If it is stable, even by a little, the phase is inserted as before.
/// \param rough log10 index without activity coefficients
double TMultiBase::CheckedAbsentIndex( long int k, double rough )
{
    const char ph = pm.PHC[k];
    if( k >= pm.FIs || ph == PH_AQUEL || ph == PH_SORPTION || ph == PH_POLYEL || ph == PH_ADSORPT || ph == PH_IONEX )
        return rough;
    long int jb = 0;
    for( long int q = 0; q < k; q++ ) jb += pm.L1[q];
    std::vector<double> yb;
    double exact = rough;
    try
    {
        const double tpd = NativeTpdPhase( k, jb, yb );
        if( std::fabs( tpd ) < 1e299 ) exact = -tpd / std::log( 10. );
    }
    catch( ... ) { return rough; }   // no better index: the rough one stays
    native_trace_decide( "roughindex phase=%s rough=%.4g exact=%.4g", char_array_to_string( pm.SF[k] + MAXSYMB, MAXPHNAME ).c_str(), rough, exact );
    return exact > 1e-6 ? rough : exact;
}

//=================================================================== old ===========================
/// Checking Karpov phase stability criteria Fa for phases and DCs.
///  Using Selekt2() algorithm by Karpov & Chudnenko (1989)
///  modified by DK in 1995 and in 2007, 2012
///  RaiseStatus: if 1 then zeroed-off DCs are raised to constant in solution phases present
///  in eq state, otherwise (0) this is skipped assuming that SpeciationCleanup will be done.
///  \return 0, if some phases were inserted and a new IPM loop is needed
///             (up to 3 loops possible);
///           1, if the IPM solution is final and consistent, no phases were inserted
///          -1, if the IPM solution is inconsistent after 3 Selekt2() loops
///  In this case, the index of most problematic phase is passed through kfr or
///  kur parameter (parameter value -1 means that no problematic phases were found)
//
long int TMultiBase::PhaseSelect( long int &kfr, long int &kur, long int RaiseStatus ) //  rLoop )
{
    long int k, j, jb, kf, ku;
    double F1, F2, *F0; // , sfactor;
    const BASE_PARAM *pa_p = base_param();
    int rLoop = -1;
//    sfactor = calcSfactor();
    if( !pm.K2 )
        for( j=0; j<pm.L; j++ )
        {                               // only after the first GEM run
            pm.GamFs[j]=pm.lnGam[j];    // Storing a copy of the ln activity coefficients term
        }

    KarpovsPhaseStabilityCriteria( );  // calculation of Karpov phase stability criteria (in pm.Falp)
    F0 = pm.Falp;

    (pm.K2)++;
    kf = -1; ku = -1;  // Index for phase diagnostics
    F1 = pa_p->DF;  // Fixed 29.10.2007  DK
    F2 = -pa_p->DFM;  // Meaning of DFM changed 02.11.2007

    for(k=0;k<pm.FI;k++)
    {
        if( F0[k] > F1 && pm.YF[k] < pm.DSM ) //  pa->p.DS )
        {            // stable phase not in mass balance - to be inserted
            F1=F0[k];
            kf=k;
        }
        if( F0[k] < F2 && pm.YF[k] >= pm.DSM ) // pa->p.DS )  // Fixed 2.11.2007
        {            // unstable phase in mass balance - to be excluded
            F2=F0[k];
            ku=k;
        }
    }
kfr = kf;
kur = ku;
    if( kfr < 0 && kur < 0 )
    {    // No phases to insert/exclude or no Fa distortions found
          // Successful end of iterations of SELEKT2()
        return 1L;
    }

    if( (F2 < -pa_p->DFM ) && ( ku >= 0 ) )
    {
        if( pm.K2 > 4 ) // Three Selekt2() loops have already been done!
                return -1L;   // Persistent presence of unstable phase(s) - bad system!

        // Excluding problematic phases
        do
        {  // excluding all phases with  F2 < DF*sfactor
            for( jb=0, k=0; k < ku; k++ )
                 jb += pm.L1[k];

            DC_ZeroOff( jb, jb+pm.L1[ku], ku ); // Zeroing the phase off
            pm.FI1--;
            // find a new phase to exclude, if any exists
            F2= -pa_p->DFM;
            ku = -1;
            for( k=0; k<pm.FI; k++ )
                if( F0[k] < F2 && pm.YF[k] >= pm.DSM )
                {
                    F2=F0[k];
                    ku=k;
                }
        }
        while( ( F2 <= -pa_p->DFM ) && ( ku >= 0 ) );
    } //if ku

    // Inserting problematic phases
    if( F1 > pa_p->DF && kf >= 0 )
    {
        if( pm.K2 > 4 )
           return -1L;   // Persistent absence of stable phase(s) - bad system!

        // There is a phase for which DF*sfactor threshold is exceeded
        do
        {   // insert this phase and set Y[j] for its components
            // with account for asymmetry and non-ideality
            for( jb=0, k=0; k < kf; k++ )
                 jb += pm.L1[k];

            DC_RaiseZeroedOff( jb, jb+pm.L1[kf], kf );

            pm.FI1++;  // check phase rule

            if( pm.FI1 >= pm.NR+1 )
               break;   // No more phases can be inserted

            // find a new phase to insert, if any exists
            F1= pm.lowPosNum; // was about 1e-16
            kf = -1;
            for( k=0; k<pm.FI; k++ )
                if( F0[k] > F1 && pm.YF[k] < pm.DSM )
                {
                    F1=F0[k];
                    kf=k;
                }
        }
        while( F1 > pa_p->DF && kf >= 0 );
        // end of insertion cycle
    } // if kf changed SD 03/02/2009

    if( RaiseStatus )
    {    // Raise zeros in DC amounts in phases-solutions in the case if some phases
         // were inserted or excluded      - this option is probably not needed at all!
         //        double RaiseZeroVal = pm.DHBM;  // Added 29.10.07  by DK
        jb=0;
        for(k=0;k<pm.FIs;k++)
        {
            if( ( pm.YF[k] >= pm.DSM ) || ( pm.pNP && rLoop < 0 ) ) // Only in phase present in mass balance!
            {                            // (acc. to definition of L_S set) PIA only if initial!
                 pm.YF[k]=0.;
                 for(j=jb;j<jb+pm.L1[k];j++)
                 {
                    if( pm.Y[j] < std::min( pm.lowPosNum, pm.DcMinM ) )  // fixed 30.08.2009
                        pm.Y[j] = RaiseDC_Value( j ); // bugfix 29.10.07
                    pm.YF[k] += pm.Y[j]; // calculate new amounts of phases
                 }
            }
            jb+=pm.L1[k];
        }
    }

    STEP_POINT("Selekt2 procedure");

    if( pm.K2 > 1 )
    { // more then the first step - but the IPM solution has not improved
//      double RaiseZeroVal = pm.DHBM*0.1;   // experimental
       for(j=0;j<pm.L;j++)
          if( fabs(pm.Y[j]- pm.XY[j]) > RaiseDC_Value( j ) ) //
               goto S6;
       // pm.PZ=2; // No significant change has been done by Selekt2()
       return 1L;
    }
S6: // copy of X vector has been changed by Selekt2() algorithm - store
    for(j=0;j<pm.L;j++)
        pm.XY[j]=pm.Y[j];

    return 0L;  // Another loop is needed
}

/// New function to improve on raising zero values in PhaseSelect() and after SolveSimplex()
double TMultiBase::RaiseDC_Value( const long int j )
{
        double RaiseZeroVal = pm.DFYsM;

        switch(pm.DCC[j] )
        {
    case DC_AQ_PROTON:
    case DC_AQ_ELECTRON:
    case DC_AQ_SPECIES:
    case DC_AQ_SURCOMP:	RaiseZeroVal = pm.DFYaqM;
                                                break;
case DC_SCM_SPECIES:
    case DC_SOL_IDEAL:
    case DC_GAS_COMP:
    case DC_GAS_H2O:
    case DC_GAS_CO2:
    case DC_GAS_H2:
    case DC_GAS_N2:	RaiseZeroVal = pm.DFYidM;
                                                break;
    case DC_AQ_SOLVENT:
    case DC_AQ_SOLVCOM: RaiseZeroVal = pm.DFYwM;
                                                break;
    case DC_SOL_MINOR: case DC_SOL_MINDEP: RaiseZeroVal = pm.DFYhM;
                                                break;
    case DC_SOL_MAJOR: case DC_SOL_MAJDEP: RaiseZeroVal = pm.DFYrM;
                                                break;
        // adsorption
    case DC_SSC_A0:    case DC_SSC_A1:    case DC_SSC_A2:    case DC_SSC_A3:    case DC_SSC_A4: // obsolete
    case DC_WSC_A0:    case DC_WSC_A1:    case DC_WSC_A2:    case DC_WSC_A3:    case DC_WSC_A4: // obsolete
    case DC_SUR_GROUP:
    case DC_SUR_COMPLEX:
    case DC_SUR_IPAIR:
    case DC_IESC_A:
    case DC_IEWC_B:		RaiseZeroVal = pm.DFYaqM;
                                                break;
    case DC_PEL_CARRIER:
    case DC_SUR_MINAL:
    case DC_SUR_CARRIER: RaiseZeroVal = pm.DFYrM;
                                                 break;
    case DC_SCP_CONDEN:	 RaiseZeroVal = pm.DFYcM;
                                                 break;
    default:
                 break;
        }
        return RaiseZeroVal;
}

//--------------------- End of ipm_chemical.cpp ---------------------------
