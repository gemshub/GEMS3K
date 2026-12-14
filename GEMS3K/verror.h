//-------------------------------------------------------------------
// $Id$
/// \file verror.h
/// Declarations of classes TError and TFatalError for error handling.
//
// Copyright (C) 1996-2012 A.Rysin, S.Dmytriyeva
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
#ifndef VERROR_H
#define VERROR_H

#include <string>
#include <spdlog/spdlog.h>

/// Default logger for gems3k library
/// The logger with this name: the one already registered, or a new one that writes to stdout in color.
/// Two copies of GEMS3K in one process (for example a static copy in one Python module and the shared
/// library in another) share the spdlog registry; creating a logger name twice would throw.
std::shared_ptr<spdlog::logger> gems3k_logger(const std::string& name);

extern std::shared_ptr<spdlog::logger> gems_logger;

extern const std::string _GEMIPM_version_stamp;

struct TError
{
    std::string mess;
    std::string title;
    TError()
    {}

    TError( const std::string& titl, const std::string& msg):
        mess(msg),
        title(titl)
    {}

//    TError( const TError& other ):
//        mess(other.mess),
//        title(other.title)
//    {}

    virtual ~TError();
};


struct TFatalError:
        public TError
{
    TFatalError()
    {}

    TFatalError(const TError& err):
        TError(err)
    {}

    TFatalError(const std::string& titl, const std::string& msg):
        TError( titl, msg )
    {}

};


[[ noreturn ]]  void Error ( const std::string& title, const std::string& message );
/// Writes an error text to the log at error level, as Error() does, without throwing.
void LogError ( const std::string& title, const std::string& message );
void ErrorIf ( bool error, const std::string& title, const std::string& message );
/// The same for text literals: the strings are made only when the error happens.
inline void ErrorIf ( bool error, const char* title, const char* message )
{
    if( error )
        Error( title, message );
}
/// Above 0 while the caller handles the error itself: Error() then logs at debug instead of error.
extern thread_local int g_errorsHandledByCaller;
/// Set from another thread (a GUI Cancel button) to stop a running calculation at its next check.
/// The retry loop starts no new attempt and the Optima solver ends its run; the call then ends as a failure.
/// The caller sets it back to false before the next calculation.
void SetCalculationCancel( bool on );
bool CalculationCancelled();


#endif  // VERROR_H

