#include <set>
#include <atomic>
#include "v_detail.h"
#include <spdlog/fmt/fmt.h>
#include <spdlog/sinks/stdout_color_sinks.h>

std::shared_ptr<spdlog::logger> gems3k_logger(const std::string& name)
{
    auto logger = spdlog::get(name);
    return logger ? logger : spdlog::stdout_color_mt(name);
}

// Thread-safe logger to stdout with colors
std::shared_ptr<spdlog::logger> gems_logger = gems3k_logger("gems3k");

TError::~TError()
{}

// Titles such as "E04IPM: Mass Balance Refinement: " already end with a colon.
static std::string logTitle( const std::string& title )
{
    const auto end = title.find_last_not_of( ": " );
    return end == std::string::npos ? title : title.substr( 0, end + 1 );
}

// Above 0 while a caller catches the error and goes on (a quick try that is followed by the full solve):
// the error is then logged at debug, not at error.
thread_local int g_errorsHandledByCaller = 0;

static std::atomic<bool> g_calculationCancel{ false };
void SetCalculationCancel( bool on ) { g_calculationCancel.store( on ); }
bool CalculationCancelled() { return g_calculationCancel.load(); }

[[ noreturn ]] void Error (const std::string& title, const std::string& message)
{
    if( g_errorsHandledByCaller > 0 )
        gems_logger->debug("{}: {}", logTitle( title ), message);
    else
        gems_logger->error("{}: {}", logTitle( title ), message);
    throw TError(title, message);
}

void LogError (const std::string& title, const std::string& message)
{
    if( g_errorsHandledByCaller > 0 )
        gems_logger->debug("{}: {}", logTitle( title ), message);
    else
        gems_logger->error("{}: {}", logTitle( title ), message);
}

void ErrorIf (bool error, const std::string& title, const std::string& message)
{
    if(error)
        Error( title, message );
}

std::string exact_number_text( double value )
{
    return fmt::format( "{}", value );
}

std::string number_text( double value, int precision )
{
    return fmt::format( "{:.{}g}", value, precision );
}

template <> double InfMinus()
{
  return DOUBLE_INFMINUS;
}
template <> double InfPlus()
{
  return DOUBLE_INFPLUS;
}
template <> double Nan()
{
  return DOUBLE_NAN;
}

template <> float InfMinus()
{
  return FLOAT_INFMINUS;
}
template <> float InfPlus()
{
  return FLOAT_INFPLUS;
}
template <> float Nan()
{
  return FLOAT_NAN;
}

