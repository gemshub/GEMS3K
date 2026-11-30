// The settings of a ThermoFun engine that works for GEMS.
#ifndef THERMOFUN_SETTINGS_H
#define THERMOFUN_SETTINGS_H

#ifndef NO_THERMOFUN

#include "ThermoFun/ThermoFun.h"
#include "jsonconfig.h"

namespace thermofun_settings
{

// Older versions of ThermoFun do not have this option: their G has no fugacity term.
template <class Preferences>
auto cancelFugacity(Preferences& p, int) -> decltype(p.cancel_fugacity_coefficient_in_gas_props = true, void())
{
    p.cancel_fugacity_coefficient_in_gas_props = true;
}
template <class Preferences>
void cancelFugacity(Preferences&, long) {}

// GEMS adds the pressure and the fugacity terms of a gas itself, so the engine gives G(T, Pr) of a gas. From ThermoFun 2.0 both terms are on by default.
inline void useStandardStateOfGases(ThermoFun::ThermoEngine& engine)
{
    // The reference is changed in place: a libThermoFun older than its installed header has no setPreferences().
    auto& preferences = engine.preferences();
    preferences.apply_pressure_correction_to_gas_props = false;
    cancelFugacity(preferences, 0);
}

// From ThermoFun 2.0 some methods have another default implementation (consistent: the derivatives agree with the values;
// selected: log K read from log K and dH). GEMS keeps the formulas it used: the implementation gems. Only the methods whose
// default changed are named: HKF88, WaterHGK84 and JohnsonNorton91 take their implementation from the record.
// Older versions of ThermoFun have no method_implementation, and the same formulas.
template <class Preferences>
auto useGemsImplementations(Preferences& p, int) -> decltype(p.method_implementation, void())
{
    for (const char* id : {"LandauHP98", "BirchMurnaghan47", "MurnaghanHP98", "PRSV86", "ChurakovGottschalk03", "SoaveRedlichKwong72",
                           "SternerPitzer94", "PengRobinson78", "CorkHP91", "LogKPolynomial", "LogKNordstromMunoz88", "LogKConstant",
                           "LogKZeroEntropy", "LogKVantHoff", "LogKConstantCp"})
        p.method_implementation[id] = "gems";
}
template <class Preferences>
void useGemsImplementations(Preferences&, long) {}

// Factor from a ThermoFun volume to cm3/mol, the unit of GEMS. ThermoFun 2.0 gives m3/mol; older versions give J/bar.
#ifdef THERMOFUN_VOLUME_SI
constexpr double volume_to_cm3 = 1e6;
#else
constexpr double volume_to_cm3 = 10.;
#endif

// The T where the difference function f of the HKF g function has faded out, from the GEMS settings (hkf-tfmax), so GEMS3K
// and GEM-Selektor use the same g function. Older versions of ThermoFun have no method_parameters and keep their own rule.
template <class Preferences>
auto useHkfFadeOut(Preferences& p, int) -> decltype(p.method_parameters, void())
{
    p.method_parameters["HKF88"]["Tfmax"] = GemsSettings::hkf_tfmax;
}
template <class Preferences>
void useHkfFadeOut(Preferences&, long) {}

// The name of a species in the ThermoFun database. The export of GEM-Selektor adds "(g)" to the name of a gas.
// A file without "(g)" names is read as before.
inline std::string substanceSymbol(const ThermoFun::ThermoEngine& engine, const std::string& name, char dcClass)
{
    const bool gas = dcClass == 'G' || dcClass == 'V' || dcClass == 'C' || dcClass == 'H' || dcClass == 'N';
    if( !gas || ( name.size() >= 3 && name.compare(name.size()-3, 3, "(g)") == 0 ) )
        return name;
    const std::string gasName = name + "(g)";
    return engine.database().containsSubstance(gasName) ? gasName : name;
}

// All settings of an engine for GEMS: the standard state of gases, the implementations of GEMS and the HKF g function of the
// GEMS settings. Call it before the first calculation.
inline void configureForGems(ThermoFun::ThermoEngine& engine)
{
    gemsSettings();   // reads the settings file once
    useStandardStateOfGases(engine);
    useGemsImplementations(engine.preferences(), 0);
    useHkfFadeOut(engine.preferences(), 0);
}

} // namespace thermofun_settings

#endif
#endif
