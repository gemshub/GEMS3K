//-------------------------------------------------------------------
// $Id: s_solmod.cpp 724 2012-10-02 14:25:25Z kulik $
//
/// \file s_solmod.cpp
/// Implementation of the TSolMod base class
//
// Copyright (c) 2007-2012  T.Wagner, D.Kulik, S.Dmitrieva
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

#include "s_solmod.h"
#include "io_template.h"
#include "io_nlohmann.h"
#include "io_simdjson.h"
#include "io_keyvalue.h"
#include "jsonconfig.h"
#include <spdlog/sinks/stdout_color_sinks.h>

// Thread-safe logger to stdout with colors
std::shared_ptr<spdlog::logger> TSolMod::solmod_logger = gems3k_logger("solmod");

//=============================================================================================
// TSolMod base class for multicomponent solid, liquid, fluid and aqueous mixtures
// (c) DK/TW 2006 (version 1)
// (c) DK/TW November 2010 (version 2)
//=============================================================================================

/// generic constructor (new)
TSolMod::TSolMod( SolutionData *sd ):
        ModCode(sd->Mod_Code), MixCode(sd->Mix_Code), PhaseName(sd->phaseName), NComp(sd->NSpecies), NPar(sd->NParams),
        NPcoef(sd->NPcoefs), MaxOrd(sd->MaxOrder),  NP_DC(sd->NPperDC), /*NPTP_DC(NPTPperDC),*/
        NSub(sd->NSublat), NMoi(sd->NMoiet), R_CONST(8.31451), Tk(sd->T_k), Pbar(sd->P_bar)
{
    DC_Names = sd->arSM;
    if( sd->MwH2O > 0. )
        MwH2O = sd->MwH2O;
    if( sd->MwMolal > 0. )
        MwMolal = sd->MwMolal;
//   NlPh = sd->NlPhs;
//    NlPc = sd->NlPhC;
    NDQFpc = sd->NDQFpDC;
//    NrcPpc = sd->NrcPpDC;
//   lPhcf = sd->lPhc;
    DQFcf = sd->arDQFc;  // read-only
//    rcpcf = sd->rcpc;  // read-only
//    if(rcpcf == NULL) NrcPpc = 0;
    //PhLin = sd->arPhLin;
//    PhLin = new long int[NlPh][2];
//    for (long int i=0; i<NlPh; i++)
//    {
//        PhLin[i][0] = sd->arPhLin[2*i];
//        PhLin[i][1] = sd->arPhLin[2*i+1];
//    }
    // pointer assignments
    aIPx = sd->arIPx;   // Direct access to index list and parameter coeff arrays!
    aIPc = sd->arIPc;
    aIP = new double[NPar];
    for(int ii=0; ii<NPar; ii++ )
        aIP[ii] = 0.0;

    aGEX = sd->arGEX;   // Reciprocal energies, Darken terms, pure fugacities of DC (corr. to TP)
    aPparc = sd->arPparc; // Partial pressures NComp
    aMoiSN = sd->arMoiSN; // End member moiety- site multiplicity number tables NComp x NSub x NMoi
    aSitFR = sd->arSitFr; // Tables of sublattice site fractions for moieties NSub x NMoi
    aDCc = sd->arDCc;
    DC_Codes = sd->DC_Codes;
    x = sd->arWx;
    phVOL = sd->aphVOL;
    phXF = sd->aphXF;
    aVol = sd->arVol;
    lnGamma = sd->arlnGam;
    lnGamConf = sd->arlnCnft;  // new double[NComp];
    //lnGamCorr = sd->arlnCnft;  // new double[NComp];
    lnGamRecip = sd->arlnRcpt; // new double[NComp];
    lnGamEx = sd->arlnExet;    // new double[NComp];
    lnGamDQF = sd->arlnDQFt;   // new double[NComp];
    CTerm = sd->arCTermt;     // Coulombic terms (new)
   // Arrays for lnGamma components - should we zero off?
    for (long int i=0; i<NComp; i++)
    {
       lnGamConf[i] = 0.0;
       lnGamRecip[i] = 0.0;
       lnGamEx[i] = 0.0;
       //lnGamCorr[i] = 0.0;
       lnGamDQF[i] = 0.0;
       CTerm[i] = 0.0;
    }
    // initialize phase properties
    Gex = 0.0; Hex = 0.0; Sex = 0.0; CPex = 0.0; Vex = 0.0; Aex = 0.0; Uex = 0.0;
    Gid = 0.0; Hid = 0.0; Sid = 0.0; CPid = 0.0; Vid = 0.0; Aid = 0.0; Uid = 0.0;
    Gdq = 0.0; Hdq = 0.0; Sdq = 0.0; CPdq = 0.0; Vdq = 0.0; Adq = 0.0; Udq = 0.0;
    Grs = 0.0; Hrs = 0.0; Srs = 0.0; CPrs = 0.0; Vrs = 0.0; Ars = 0.0; Urs = 0.0;
    alloc_multisite();
    init_multisite();
}


/// generic constructor (new) for calling from DComp/DCthermo calculations
TSolMod::TSolMod( long int NSpecies, char Mod_Code,  double T_k, double P_bar ):
        ModCode(Mod_Code), MixCode(0), PhaseName("undef"), NComp(NSpecies),  NPar(0),
        NPcoef(0), MaxOrd(0),  NP_DC(0), /*NPTP_DC(NPTPperDC),*/
        NSub(0), NMoi(0), R_CONST(8.31451), Tk(T_k), Pbar(P_bar)
{
    // pointer assignments (blocked direct access)
    aIPx = 0;   // Direct access to index list and parameter coeff arrays!
    aIPc = 0;
    aIP = 0;
    aGEX = 0;   // Reciprocal energies, Darken terms, pure fugacities of DC (corr. to TP)
    aPparc = 0; // Partial pressures NComp
    aMoiSN = 0; // End member moiety- site multiplicity number tables NComp x NSub x NMoi
    aSitFR = 0; // Tables of sublattice site fractions for moieties NSub x NMoi
    aDCc = 0;
    DC_Codes = 0;
    x = 0;
    phVOL = 0;
    phXF = 0;
    aVol = 0;
    lnGamma = 0;
    lnGamConf = 0;
    lnGamRecip = 0;
    lnGamEx = 0;
    CTerm = 0;

    // initialize phase properties
    Gex = 0.0; Hex = 0.0; Sex = 0.0; CPex = 0.0; Vex = 0.0; Aex = 0.0; Uex = 0.0;
    Gid = 0.0; Hid = 0.0; Sid = 0.0; CPid = 0.0; Vid = 0.0; Aid = 0.0; Uid = 0.0;
    Gdq = 0.0; Hdq = 0.0; Sdq = 0.0; CPdq = 0.0; Vdq = 0.0; Adq = 0.0; Udq = 0.0;
    Grs = 0.0; Hrs = 0.0; Srs = 0.0; CPrs = 0.0; Vrs = 0.0; Ars = 0.0; Urs = 0.0;
}


bool TSolMod::testSizes( SolutionData *sd )
{
  return( ( ModCode == sd->Mod_Code) && (NComp == sd->NSpecies) && ( NPar == sd->NParams) &&
          ( NPcoef == sd->NPcoefs) && (MaxOrd == sd->MaxOrder) &&  ( NP_DC == sd->NPperDC) &&
          ( NSub == sd->NSublat ) && ( NMoi == sd->NMoiet ) && (MixCode == sd->Mix_Code) );
}


TSolMod::~TSolMod()
{
   if( aIP )        // Bugfix 07.12.2010 DK
      delete[] aIP;

   free_multisite();
}


/// allocates memory for multisite data
void TSolMod::alloc_multisite()
{
   long int j, s;
   if( !NSub || !NMoi )
       return;   // This is not a multi-site model
   // work array allocation
   y = new double *[NSub];
   for( s=0; s<NSub; s++)
   {
        y[s] = new double[NMoi];
   }
   mn = new double **[NComp];

   for(j=0; j<NComp; j++)
   {
        mn[j]   = new double *[NSub];
        for(s=0; s<NSub; s++)
        {
            mn[j][s] = new double [NMoi];
            // for(long int m=0; m<NMoi; m++) {
            //     mn[j][s][m] = 0.;
            // }

        }
   }
   mns = new double[NSub];
   // for(j=0; j<NSub; j++) {
   //     mns[j] = 1.;
   // }
}


/// returns 0 if Ok or this is not a multi-site model;
/// returns j >=1 - end member index for which the total site multiplicity is different
/// from that for the previous end member (this is an error)
long int TSolMod::init_multisite()
{
    std::string deb_info;
    long int j, s, m, k=0;
    if( !NSub || !NMoi )
        return 0;   // This is not a multi-site model

    for( s=0; s<NSub; s++)
        for( m=0; m<NMoi; m++)
            y[s][m] = 0.0;
    // copying multiplicity numbers
    for( j=0; j<NComp; j++)
        for( s=0; s<NSub; s++)
            for( m=0; m<NMoi; m++)
            {  // extracting multiplicity numbers
                mn[j][s][m] = aMoiSN[k];
                k++;
            }

    if(TSolMod::solmod_logger->should_log(spdlog::level::trace)) {
        solmod_logger->trace("!!! phase: {}", PhaseName);
        for( j=0; j<NComp; j++) {
            for( s=0; s<NSub; s++) {
                deb_info += to_string(mn[j][s], NMoi);
                deb_info += "\n";
            }
            deb_info += "\n";
        }
        solmod_logger->trace("array of end member moiety-site multiplicity numbers [NComp={}][NSub={}][NMoi={}]:  {}",
                            NComp, NSub, NMoi, deb_info);
    }

    // calculation of total site multiplicity numbers
    double mnsj;
    for( s=0; s<NSub; s++) {
        for( j=0; j<NComp; j++) {
            mnsj = 0.;
            for( m=0; m<NMoi; m++ ) {
                mnsj += mn[j][s][m];     // eq 5.1-6
            }
            if( !j ) {
                mns[s] = mnsj;  // use NormDoubleRound(mnsj, 6)?
            }
            else {  // comparing with mns for previous end member
                if( fabs( mns[s] - mnsj ) > 1e-6 )  // bugfix 06.06.2011 DK
                { // error - inconsistent multiplicity number in different end members
                    solmod_logger->warn("Phase {}: end member {} has a different site multiplicity for sublattice {} ({} vs {}). Try: check the end-member site-fraction definitions of this phase.",
                                        PhaseName, j, s, mns[s], mnsj);
                    //return j; // returns the end member index
                }
                //              mns[s] = mnsj;
            }
        }
    }

    if(TSolMod::solmod_logger->should_log(spdlog::level::trace)) {
        // debug print
        deb_info = to_string(mns, NSub);
        solmod_logger->trace("array of total site multiplicities: NSub = {}:  {}", NSub, deb_info);
    }
    return 0;
}

/// frees memory for sublattice data
void TSolMod::free_multisite()
{
    long int j, s;
    if( !NSub || !NMoi )
        return;   // This is not a multi-site model
    for( s=0; s<NSub; s++)
    {
           delete[]y[s];
    }
    delete[]y;

    for(j=0; j<NComp; j++)
    {
           for(s=0; s<NSub; s++)
           {
               delete[]mn[j][s];
           }
    }
    for(j=0; j<NComp; j++)
    {
           delete[]mn[j];
    }
    delete[]mn;
    delete[]mns;
}


/// site fractions
void TSolMod::return_sitefr()
{
    long int s, m, k=0;
    if( !NSub || !NMoi )
        return;   // This is not a multi-site model

    for( s=0; s<NSub; s++)
        for( m=0; m<NMoi; m++)
        {   // returning site fractions into TMulti
            aSitFR[k] = y[s][m]; k++;
        }
}


/// site fractions
void TSolMod::retrieve_sitefr()
{
    long int s, m, k=0;
    if( !NSub || !NMoi )
        return;   // This is not a multi-site model

    for( s=0; s<NSub; s++)
        for( m=0; m<NMoi; m++)
        {   // returning site fractions into TMulti
           y[s][m] = aSitFR[k];  k++;
        }
}


/// updates P and T in TSolMod if those have changed
long int TSolMod::UpdatePT ( double T_k, double P_bar )
{
	  Tk = T_k;
	  Pbar = P_bar;
	  return 0;
}

/// Calculation of configurational terms for the ideal mixing (c) DK, TW Nov. 2010
/// Based upon the formalism of Price (1985)
/// Returns 0 if calculated o.k., or 1 if this is not a multi-site model
long int TSolMod::IdealMixing()
{
    long int j,s,m;

    if( !NSub || !NMoi )
    {
        for( j=0; j<NComp; j++)
             lnGamConf[j] = 0.;
        return 1;   // this is not a multi-site model - bailing out
    }

    double mnsxj, lnaconj;
    // calculation of site fractions
    for( s=0; s<NSub; s++)
    {
        for( m=0; m<NMoi; m++)
        {
            mnsxj = 0.;
            for( j=0; j<NComp; j++)
               mnsxj += mn[j][s][m] * x[j];
            // calculation of site fraction (eq 5.1-10)
            y[s][m] = mnsxj/mns[s];
        }
    }

    return_sitefr(); // sending site fractions back to TMulti

    // Calculation of the ideal activity cnf term and fictive activity coefficient
    // for each end member
    for( j=0; j<NComp; j++)
    {
        lnaconj = 0.0;        // Eq 5.1-8
        for( s=0; s<NSub; s++)
            for( m=0; m<NMoi; m++)
            {
              if( noZero(mn[j][s][m]) && y[s][m] > 1e-32 ) // check threshold
                lnaconj += mn[j][s][m] * log( y[s][m] / mn[j][s][m] * mns[s] );
            }
        // Calculation of the fictive activity coefficient  eq 5.1-14
        lnGamConf[j] = 0.;
        if(x[j] > 1e-32 )  // Check threshold
            lnGamConf[j] = lnaconj - log(x[j]);
                // lnGamRecip[j] = 0.;
                // lnGamEx[j] =0.;
    }

    return 0;
}

/// configurational entropy
double TSolMod::ideal_conf_entropy()
{
    long int j,s,m;

    if( !NSub || !NMoi )
    {   // This is default (simple mixing) model
        double si;
        si = 0.0;
        for(j=0; j<NComp; j++)
        {
           if ( x[j] > 1.0e-32 )
              si += x[j]*log(x[j]);
        }
        auto Sid1 = (-1.)*R_CONST*si;
        return Sid1;
    }

    // calculation of the multi-site configurational entropy
    retrieve_sitefr();
    double sic, sis, Sicnf;
    sic = 0.0;
    for(s=0; s<NSub; s++)   // Eq 1 from Hillert 2001 (J.Alloys Compounds 320, 161-176)
    {              // see also eq 5.36 in the book by Lucas et al. 2007 (page 95)
        sis = 0.0;
        for( m=0; m<NMoi; m++ )
        {   // contribution per one s-th sublattice
            if ( y[s][m] > 1.0e-32 )
                sis += y[s][m] * log( y[s][m] );
        }
        sic += mns[s] * sis;
    }
    // An end member with several moieties on one site has activity 1 when it is pure (IdealMixing()). So its own mixing term is
    // not part of the mixing entropy. CEF and MBW have their own IdealMixing() without this term.
    if( ModCode != SM_CEF && ModCode != SM_MBW )
        for( j=0; j<NComp; j++ )
            for( s=0; s<NSub; s++ )
                for( m=0; m<NMoi; m++ )
                    if( noZero( mn[j][s][m] ) )
                        sic -= x[j] * mn[j][s][m] * log( mn[j][s][m]/mns[s] );
    Sicnf = (-1.)*R_CONST*sic;
    return Sicnf;
}

void TSolMod::to_json_file(const std::string& path) const
{
    std::fstream ff(GemsSettings::with_directory(path), std::ios::out);
    ErrorIf(!ff.good(), path, "Fileopen error");
    to_json_stream(ff);
}

void TSolMod::to_json_stream(std::ostream& ff) const
{
#ifdef USE_NLOHMANNJSON
    io_formats::NlohmannJsonWrite out_format( ff, "set_name", true);
#else
    io_formats::SimdJsonWrite out_format( ff, "set_name", true );
#endif
    out_format.put_head( PhaseName, "tsolmod");
    io_formats::TPrintArrays  prar( 0, {}, out_format );

    prar.addField("PhaseName", PhaseName);
    prar.addField("Tk", Tk);
    prar.addField("Pbar", Pbar);

    prar.addField("ModCode", ModCode);
    prar.addField("MixCode", MixCode);
    prar.addField("NComp", NComp);
    prar.addField("NPar", NPar);
    prar.addField("NPcoef", NPcoef);
    prar.addField("MaxOrd", MaxOrd);
    prar.addField("NP_DC", NP_DC);
    prar.addField("NSub", NSub);
    prar.addField("NMoi", NMoi);
    prar.addField("NDQFpc", NDQFpc);
    prar.writeArray( "phVOL",  phVOL, 1L );

    prar.writeArray( "aIPx",  aIPx, NPar*MaxOrd );
    prar.writeArray( "aIPc",  aIPc, NPar*NPcoef );
    prar.writeArray( "aDCc",  aDCc, NComp*NP_DC );
    prar.writeArray( "DCNL", DC_Names[0], NComp, MAXDCNAME );
    prar.writeArray( "DC_Codes",  DC_Codes, NComp, 1L );
    prar.writeArray( "aGEX",  aGEX, NComp );
    prar.writeArray( "aPparc",  aPparc, NComp );
    prar.writeArray( "aVol",  aVol, NComp );
    prar.writeArray( "aWx",  x, NComp );
    prar.writeArray( "lnGamma",  lnGamma, NComp );
    prar.writeArray( "DQFcf",  DQFcf, NComp*NDQFpc );
    prar.writeArray( "aSitFR",  aSitFR, NSub*NMoi );
    prar.writeArray( "aMoiSN",  aMoiSN, NComp*NSub*NMoi );
    out_format.dump( true );
}

void TSolMod::to_text_file(const std::string& path, bool append) const
{
    std::ios::openmode mod = std::ios::out;
    if( append )
        mod = std::ios::out|std::ios::app;
    std::fstream ff(GemsSettings::with_directory(path), mod );
    ErrorIf( !ff.good() , path, "Fileopen error");

    io_formats::KeyValueWrite out_format( ff );
    out_format.put_head( PhaseName, "tsolmod");
    io_formats::TPrintArrays<io_formats::KeyValueWrite>  prar( 0, {}, out_format );

    prar.addField("PhaseName", PhaseName);
    prar.addField("Tk", Tk);
    prar.addField("Pbar", Pbar);
    if(NPar)
        prar.writeArray( "aIP",  aIP, NPar );
    prar.writeArray( "aGEX",  aGEX, NComp );
    prar.writeArray( "aPparc",  aPparc, NComp );
    prar.writeArray( "aWx",  x, NComp );
    prar.writeArray( "aVol",  aVol, NComp );
    prar.writeArray( "lnGamma",  lnGamma, NComp );
    prar.writeArray( "lnGamConf", lnGamConf, NComp );
    prar.writeArray( "lnGamRecip",  lnGamRecip, NComp );
    prar.writeArray( "lnGamEx",  lnGamEx, NComp );
    prar.writeArray( "lnGamDQF",  lnGamDQF, NComp );
    // not use prar.writeArray( "CTerm",  CTerm, NComp );
    prar.writeArray( "Gex",  &Gex, 7L );
    prar.writeArray( "Gid",  &Gid, 7L );
    prar.writeArray( "Gdq",  &Gdq, 7L );
    prar.writeArray( "Grs",  &Grs, 7L );
    prar.writeComment( true, "-----------------------------------\n");
}


//--------------------- End of s_solmod.cpp ----------------------------------------
