#pragma once

#include <vector>
#include <map>
#include <set>
#include <optional>
#include <algorithm>
#include "verror.h"

/// Get home directory in  C++
std::string  home_dir();

#ifdef USE_NLOHMANNJSON

#include <nlohmann/json.hpp>

class JsonConfigSection
{
public:
    JsonConfigSection(const std::string& filename);

    explicit JsonConfigSection(nlohmann::json arg_json):
        obj_json(arg_json)
    {}

    template <typename T>
    T get_as() const {
        return obj_json.get<T>();
    }

    bool contains(const std::string& name_token ) const
    {
        return obj_json.contains(name_token);
    }

    bool is_string() const
    {
        return obj_json.is_string();
    }

    std::optional<JsonConfigSection> section(const std::string &variable_name_path) const;
    std::vector<JsonConfigSection> to_vector();
    std::string to_string() const
    {
        return obj_json.dump(4);
    }

protected:
    nlohmann::json obj_json;  // Store a pointer to the config file

};

#else


class JsonConfigSectionImpl;

class JsonConfigSection
{
public:
    JsonConfigSection(const std::string& filename);

    explicit JsonConfigSection(const JsonConfigSectionImpl& arg_json);

    template <class T>
    T get_as() const {
        if(std::is_integral_v<T>) {
            return static_cast<T>(as_int());
        }
        else if(std::is_floating_point_v<T>) {
            return static_cast<T>(as_double());
        }
    }

    bool contains(const std::string& name_token ) const;
    bool is_string() const;
    std::optional<JsonConfigSection> section(const std::string &variable_name_path) const;
    std::string to_string() const;
    std::vector<JsonConfigSection> to_vector();

protected:

    // Internal structure of file data
    std::shared_ptr<JsonConfigSectionImpl> impl;

    int64_t as_int() const;
    double as_double() const;

};

template <>  std::string JsonConfigSection::get_as<std::string>() const;
template <>  bool JsonConfigSection::get_as<bool>() const ;
template <>  std::map<std::string, std::vector<std::string>> JsonConfigSection::get_as<std::map<std::string, std::vector<std::string>>>() const;
template <>  std::vector<std::string> JsonConfigSection::get_as<std::vector<std::string>>() const;
template <>  std::set<std::string> JsonConfigSection::get_as<std::set<std::string>>() const;

#endif

/// Definition of json based section settings
class TJsonConfig
{
    JsonConfigSection section_object;

public:

    TJsonConfig(const std::string& filename):
        section_object(filename)
    {}

    explicit TJsonConfig(JsonConfigSection arg_json):
        section_object(arg_json)
    {}

    std::optional<TJsonConfig> section(const std::string &variable_name_path) const
    {
        auto opt_result =  section_object.section(variable_name_path);
        if (!opt_result) {
            return std::nullopt;
        }
        return TJsonConfig(*opt_result);
    }

    /// Check if a section object contains a certain jsonpath.
    bool contains(const std::string& variable_name_path) const
    {
        std::optional<TJsonConfig> opt_result = section(variable_name_path);
        if (!opt_result) {
            return false;
        }
        return true;
    }

    bool is_string() const
    {
        return section_object.is_string();
    }

    template <typename T>
    T get_as() const
    {
        return section_object.get_as<T>();
    }

    template <typename T>
    std::optional<T> value(const std::string& variable_name_path) const
    {
        std::optional<TJsonConfig> opt_result =  section(variable_name_path);
        if (!opt_result) {
            return std::nullopt;
        }
        return opt_result->get_as<T>();
    }

    template <typename T>
    T value_or_default(const std::string& variable_name_path, T default_value) const
    {
        std::optional<T> maybe = value<T>(variable_name_path);
        return maybe.value_or(default_value);
    }

    template <typename T>
    T value_must_exist(const std::string& variable_name_path) const
    {
        std::optional<T> maybe = value<T>(variable_name_path);
        if (!maybe) {
            Error( variable_name_path, "The variable is missing.");
        }
        return *maybe;
    }

    std::vector<TJsonConfig> to_vector()
    {
        auto section_vector = section_object.to_vector();
        std::vector<TJsonConfig> config_as_vector;
        std::transform(
                    section_vector.begin(),
                    section_vector.end(),
                    std::back_inserter(config_as_vector),
                    [](JsonConfigSection item) { return TJsonConfig(item); });
        return config_as_vector;
    }

    /// @brief Dump section to JSON string.
    std::string dump() const
    {
        return  section_object.to_string();
    }

};

/// \class GemsSettings - storing internal preferences
class GemsSettings: public TJsonConfig
{

public:

    /// Task settings file name
    static std::string settings_file_name;

    /// Path to logger data (by default empty)
    static std::string data_logger_directory;

    static std::string logger_section_name;
    static std::set<std::string> default_gems3k_loggers;
    static std::string gems3k_logger_pattern;
    static size_t log_file_size;
    static size_t log_file_count;
    static bool log_thermodynamic;
    /// HKF g function: T (K) where its difference function f has faded out, key "hkf-tfmax" of the section "thermodynamics".
    /// 628.15 (355 C) is the rule of SUPCRT92. A higher value fades f out smoothly between 355 C and this T.
    static double hkf_tfmax;

    /// Failure reports, section "failure" of the settings file. A failed GEM_run() call gets a report with the
    /// reason and tips (key "report", default true). Only the first "report-max" reports are logged (default 10);
    /// later ones are kept in TNode::lastFailureReport() only. A BAD result is reported only with "report-bad" (default false).
    /// The first "dump-max" failed calls also write their
    /// input files and the report into "dump-directory" (default 1 call; the logs directory or the current one).
    static bool failure_report;
    static long failure_report_max;
    static long failure_dump_max;
    static std::string failure_dump_directory;
    /// A BAD result (a result that did not pass every check) gets a report only if this is true (key "report-bad", default false).
    static bool failure_report_bad;
    /// Set the failure reports from a program. A negative limit leaves that limit unchanged.
    /// report_bad: 1 reports BAD results too, 0 reports only failures without a result, -1 leaves it unchanged.
    static void set_failure_report( bool on, long report_max = -1, long dump_max = -1, int report_bad = -1 );

    /// Warning about a solution phase that would lower the energy at another composition, section "warnings" of the settings
    /// file, key "phase-split" (default true). Shown once per process.
    /// AIA and SIA make the test only for the first good answer of a loaded system.
    static bool phase_split_warning;
    /// Warning when a result does not keep the limit of a solution phase (amru, amrl), which the solvers do not use: section
    /// "warnings" of the settings file, key "phase-limits" (default true). Shown once per process.
    static bool phase_limit_warning;
    /// Warning about surface phases that are set up wrongly (no solid that carries the surface, or several models of one
    /// surface), key "surface-phases" (default true). Each kind is shown once per process.
    static bool surface_phase_warning;

    /// Add default logger directory if only the file name
    static std::string with_directory(const std::string& logfile_name);
    /// "~" generally refers to the user's home directory
    static std::string expand_home_dir(const std::string &in_path);

    /// Constructor
    explicit GemsSettings(const std::string& config_file_path=GemsSettings::settings_file_name);
    virtual ~GemsSettings();

    /// Remove logging to stdout, logging data only to text file logfile_name
    void gems3k_clear_loggers(const std::string &logfile_name);
    /// Update chemicalfun logger settings
    /// @param use_cout:      show/hide logging to stdout
    ///        logfile_name:  add logging to rotating file name (hide if empty)
    ///        log_level:     set login level for all loggers
    void gems3k_update_loggers(bool use_stdout, const std::string &logfile_name, size_t log_level);

    /// Update only log_level for all loggers
    void gems3k_update_log_level(size_t log_level);

private:

    // logger internal data --------------------------------
    std::optional<TJsonConfig> log_section;
    std::set<std::string> gems3k_loggers = default_gems3k_loggers;
    std::string gems3k_logger_level = "warn";

    /// Get the output level for module logger.
    /// @param module_name Name of the logger.
    spdlog::level::level_enum get_level(const std::string& module);

    /// Update/reread spdlog settings
    bool update_logger();

};

GemsSettings& gemsSettings();
