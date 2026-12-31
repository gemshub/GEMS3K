
##  using [spdlog](https://github.com/gabime/spdlog/tree/master) 

Very fast, header only, C++ logging library. 

source https://github.com/gabime/spdlog/tree/master

documentation https://spdlog.docsforge.com/master/

### Install spdlog

Header only version (default) 

```sh
        git clone https://github.com/gabime/spdlog -b v1.11.0  && \
        cd spdlog/include && \
        sudo cp -r spdlog /usr/local/include

```

Compiled version ( must build with ```cmake .. -DUSE_SPDLOG_PRECOMPILED=ON```)

* Ubuntu: apt-get install libspdlog-dev

* Homebrew: brew install spdlog

* Building spdlog library


### Brief

spdlog levels :  trace = 0, debug = 1, info = 2, warn = 3, err = 4, critical = 5, off = 6


```c++

inline spdlog::level::level_enum from_str(const std::string &name)
{
    static std::unordered_map<std::string, level_enum> name_to_level = // map string->level
        {{level_names[0], level::trace},                               // trace
            {level_names[1], level::debug},                            // debug
            {level_names[2], level::info},                             // info
            {level_names[3], level::warn},                             // warn
            {level_names[4], level::err},                              // err
            {level_names[5], level::critical},                         // critical
            {level_names[6], level::off}};                             // off

    auto lvl_it = name_to_level.find(name);
    return lvl_it != name_to_level.end() ? lvl_it->second : level::off;
}

```

All loggin levels can be changed directly by name. See API spdlog

```c++
   auto logger = spdlog::get("chemicalfun");
   logger->set_level(spdlog::level::info);
```


### Used loggers into code

 Thread-safe logger to stdout with colors and/or to file loggers
 
 Currently, such loggers are implemented for gems3k and additional for gems3gui, thermofun, and chemicalfun. It is possible to find loggers by name and change the level or remove logging. 

 All file loggers write to the working directory, but this can be fixed by changing GemsSettings::data_logger_directory. For example for GEMSGUI  GemsSettings::data_logger_directory = ~/Library/Gems3/logs.

```c++
std::shared_ptr<spdlog::logger> gems_logger = spdlog::stdout_color_mt("gems3k");

std::shared_ptr<spdlog::logger> TMulti::ipm_logger = spdlog::stdout_color_mt("ipm");

std::shared_ptr<spdlog::logger> TNode::node_logger = spdlog::stdout_color_mt("tnode");

std::shared_ptr<spdlog::logger> TKinMet::kinmet_logger = spdlog::stdout_color_mt("kinmet");

std::shared_ptr<spdlog::logger> TSolMod::solmod_logger = spdlog::stdout_color_mt("solmod");

std::shared_ptr<spdlog::logger> gui_logger = spdlog::stdout_color_mt("gems3gui");

std::shared_ptr<spdlog::logger> thfun_logger = spdlog::stdout_color_mt("thermofun");

std::shared_ptr<spdlog::logger> chfun_logger = spdlog::stdout_color_mt("chemicalfun");
```

Only file logger ( old ipmlog.txt file)

```c++
// a rotating file sink (default 1 MiB, 1 file) that creates ipmlog.txt when the first message is written
std::shared_ptr<spdlog::logger> TNode::ipmlog_file;   // logger name "ipmlog"
```


### `update_loggers` — what each value means

`GemsSettings::gems3k_update_loggers(use_stdout, logfile_name, log_level)` is the call behind `xGEMS::update_loggers(...)` and
`xgems.update_loggers(...)` in Python. It applies to every logger listed above (`gems3k`, `ipm`, `tnode`, `kinmet`, `solmod`,
`thermofun`, `chemicalfun`), and it also sets the level of the `ipmlog` file logger. The `ipmlog` logger exists only after the first
`TNode` is made. Call `update_loggers` after that, or the `ipmlog` level is not changed.

| Argument | Value | Effect |
|---|---|---|
| `use_stdout` (xGEMS: `use_cout`) | `true` | Messages are also written to the console (stdout), coloured, with pattern `[%n] [%^%l%$] %v` (logger name, level, text). |
| | `false` | Nothing is written to the console. |
| `logfile_name` | a name, e.g. `"xGEMS.log"` | Messages are also written to this rotating file (default size 1 MiB, 1 file), in `GemsSettings::data_logger_directory` (the working directory by default). The file is created when the **first message** is written, so no empty file is left when nothing is logged. |
| | `""` (empty) | No shared log file. The solver can still write `ipmlog.txt`. `pa_PSM = 0` stops some records only. To write no `ipmlog.txt`, set `log_level` 6 after the first `TNode` is made. |
| `log_level` | 0 `trace` | All messages. Trace messages show the solver path decisions, for example `ITF=.. IT=..  ! PIA->AIA on E04IPM` in `ipmlog`. |
| | 1 `debug` | Debug messages and above, without trace messages. Debug messages give one line per equilibrium run, for example `GEMIPM TC=..`. Also the details of attempts that a retry recovered, and the notes of the **Optima** solver (see below). |
| | 2 `info` | Info messages and above, without debug messages. Info messages give one line for each choice of route the solver makes: retries, fallbacks, the quick first try, the dry-out steps. |
| | 3 `warn` | Warnings only and above: failed or doubtful calculations (error code and text). A failed attempt that a retry recovered prints nothing at this level. xGEMS starts with this level (`update_loggers(false, "xGEMS.log", 3)` at import). |
| | 4 `err` | Errors and above. |
| | 5 `critical` | Only critical errors. |
| | 6 `off` | Nothing is logged. |

Without a configuration file, or when its `log` section gives no `level`, the level is `warn`; a `log_level` above 6 also means `warn`.
Start-up messages (configuration read, system loaded, thermodynamic data read) are at `debug`.

A message is shown only if its level is at least `log_level`. Changing the level does not change where messages go, and the
call replaces the sinks of all loggers, so call it once with all three values.

**Optima notes.** In builds with the Optima solver, the notes printed by Optima (for example *"Proceeding with linear-search
algorithm even though current Newton step is not a descent direction"*) are sent to the `tnode` logger at level `debug`. The
solver goes on after each note, so they are details. They follow `update_loggers`: on the console only if `use_stdout` is
true and `log_level <= 1`, in the log file if a file is given and `log_level <= 1`, nowhere if `log_level >= 2`. (Optima itself prints to `std::cout` when it is used without GEMS3K.)

**`ipmlog.txt` and `pa_PSM`.** The IPM solver writes its own diagnostics to `ipmlog.txt` (logger `ipmlog`). How much it writes
is set by the project setting `pa_PSM` (0 = fewest records, 2 = also warnings, 3 = detailed trace) *and* by the logger level above.
With `pa_PSM = 0` some records (debug entries, the error summary) are still written. Log level 6 writes nothing. The
file is created when the first message is written.

### API for changing loggers settings in source code


```c++

/// Remove logging to stdout, logging data only to text file logfile_name
    void gems3k_clear_loggers(const std::string &logfile_name);

/// Update chemicalfun logger settings
/// @param use_cout:      show/hide logging to stdout
///        logfile_name:  add logging to rotating file name (hide if empty)
///        log_level:     set login level for all loggers
void gems3k_update_loggers(bool use_stdout, const std::string &logfile_name, size_t log_level);

```


Example for gems3kgui


```c++

    gemsSettings().gems3k_update_loggers( true, "gems3k_gui.log", spdlog::level::info);
    gui_logger->set_level(spdlog::level::info);

```

### Using configuration file (*gems3k-config.json*) for changing loggers settings without rebuilding

To read config data add access to ```gemsSettings()``` object.


* **log.level**     - level for all loggers except defined into log.module_level 
* **log.module_level**  - specific level for particular logger
  The loggers `thermofun` and `chemicalfun` show only errors by default. Their warnings are about the thermodynamic data.
  To see them, set their level here, for example `"thermofun": "warn"`.
* **log.modules**   - list of existing loggers
* **log.file**  - description of rotating file sink based on size 
* **log.file.modules**  - list of loggers to file
* **log.file.pattern** - pattern for loggers to file (by default *"[%n] [%^%l%$] %v"*)

* **log.stdout.modules** - list of loggers to stdout with colors (by default all)
* **log.stdout.pattern** - pattern for loggers to stdout with colors (by default *"[%n] [%^%l%$] %v"*)

* **log.logs-directory** - all file loggers write to the directory
* **log.thermodynamic-log** - enable/disable generating thermodynamic-log-lookup.csv (posible only if defined USE_THERMO_LOG)


```json

{
    "log": {
        "level": "info",
        "modules": [
            "gems3k",
            "ipm",
            "tnode",
            "kinmet",
            "solmod",
            "thermofun",
            "chemicalfun"
        ],
        "module_level": {
            "chemicalfun": "trace",
            "gems3k": "debug",
            "ipm": "info",
            "thermofun": "trace"
        },
        "file": {
            "count": 10,
            "modules": [
                "ipm",
                "thermofun",
                "chemicalfun"
            ],
            "path": "gems3k-log.txt",
            "size": 10000000
        }
     }
}


```


### Failure reports

A failed `GEM_run()` call gets a failure report. A failed call has an error status (ERR_GEM_...): it gives no result.
A BAD result (BAD_GEM_...) writes one short line to the log.
xGEMS also shows this line as a Python `RuntimeWarning`.
After **failure.report-max** lines, one notice is shown, and later lines go to the debug level.
A BAD result gets a full report only if **failure.report-bad** is `true`.
The report gives the status and its meaning, the error code, the message, the meaning of the code and tips.
The tips do not name the mode that failed. The report also gives the iterations (for HOP and SHP: of each solver in the last attempt) and the versions of GEMS3K, ChemicalFun, ThermoFun and Optima.
For a BAD result, the report tells where the answer comes from. It lists the three elements with the largest relative mass balance difference, with the amounts in mol.
GEMS3K writes the report to the `tnode` logger at error level.
`TNode::lastFailureReport()` returns the report of the last call.
`TNode::failureMessage()` returns the text to show to the user for the last call.
xGEMS shows this text as a Python `RuntimeWarning`.

A loop with many failed calls must not get too many messages.
Thus GEMS3K shows only the first reports, then one notice.
Later reports go to the debug level, and `lastFailureReport()` still returns them.
The limits count all failed calls of the program, in all nodes and threads.

The first failed calls also write a dump into the dump directory.
A dump is a GEMS3K input set (`-dat.lst`, `-dch`, `-ipm`, `-dbr` and, for a ThermoFun set, `-fun`).
The file names start with `gems3k-failure-`, then the mode and the status, for example `gems3k-failure-AIA-status4-20261130_173012-1-dat.lst` (local date and time, then the number of the failure).
You can load it and run the same call again.
The file `-report.txt` holds the report and the last system of equations of the GEMS3K IPM solver.
The rows and the columns of this matrix are elements.
A key in the file names them and tells what each entry means.
This matrix is the Jacobian of the element balances. In a mass balance refinement step, it is scaled.
The file `-jacobian.csv` holds the same matrix and the right-hand side `b` in full precision.

Settings, in the section "failure" of *gems3k-config.json*:

* **failure.report** - make failure reports (default `true`). With `false`, GEMS3K makes no report and no dump.
* **failure.report-max** - number of reports to show (default 10).
* **failure.report-bad** - also make a report for a BAD result, a result that did not pass every check (default `false`).
* **failure.dump-max** - number of failed calls that write a dump (default 1). Use 0 for no dump.
* **failure.dump-directory** - directory for the dumps (default: **log.logs-directory**, else the current directory).

```json
{
    "failure": {
        "report": true,
        "report-max": 10,
        "report-bad": false,
        "dump-max": 1,
        "dump-directory": "gems3k-failures"
    }
}
```

In source code: `GemsSettings::set_failure_report( on, report_max, dump_max, report_bad )`.
In xGEMS: `xgems.set_failure_report(on, report_max, dump_max, report_bad)`.
A negative value keeps the current value.

### Warning about an unstable solution phase

GEMS3K can find that a solution phase is not stable at its composition. Then a part of the
phase with another composition lowers the energy, and the result may not be the true equilibrium. Usually the phase
splits into two phases, but the project contains only one. Add a second copy of the phase to the project, or check its
interaction parameters. GEMS3K shows this warning once per process.

In AIA and SIA, GEMS3K tests only the first good answer after a system is loaded, because the test can cost more than a
warm calculation. If a phase becomes unstable later, for example in a temperature series, there is no warning. There is
no test with a kinetic time step.

In AOP, SOP, HOP and SHP, the warning uses the stability test of `pa_OptimaDenseRetry`. There is no warning if this test
does not run: if `pa_OptimaDenseRetry` or `pa_OptimaLowRankSolve` is 0, with a pH or Eh target, or with a kinetic time step.

To switch it off, use the section "warnings" of *gems3k-config.json*:

```json
{
    "warnings": {
        "phase-split": false
    }
}
```

In source code: `GemsSettings::phase_split_warning = false`. `TNode::phaseSplitNote()` gives the text if the last call has shown
the warning. `TNode::showPhaseSplitWarningAgain()` lets the next system show it again.

In AIA and SIA, this also switches off the test. The test takes time once for each loaded system. For most systems this
time is short. For a phase with many end members on several sites, for example the C-S-H model CASH+, it can be 0.05 s,
which is longer than the calculation. Switch the test off if a program loads such a system many times. The results do
not change.

### Warning about the limit of a solution phase

GEMS3K does not limit the total amount of a solution phase. The values `amru` and `amrl` in the DBR file have no effect on
the result, in all modes. If the result does not keep such a limit, GEMS3K shows a warning. Set limits for the species of the
phase (`dul`, `dll`). Limits of pure phases work, because they are species limits.

GEMS3K shows this warning once per process. There is no warning for a phase with kinetics. To switch it off, set
`"phase-limits": false` in the section "warnings" of *gems3k-config.json*, or `GemsSettings::phase_limit_warning = false` in
source code.

### Warnings about surface phases

A surface phase (class `x`) needs a species of the solid that carries the surface. This species gives the mass and the
area of the surface. GEMS3K checks the surface phases at the start of each call, in all modes:

- **A surface phase has no such species.** An example is an element of the solid that is not in the system. GEMS3K leaves
  the phase out of the calculation and shows a warning. If an element of the phase has no other species, the call stops
  with the error E22IPM. Add the solid to the system, or remove the elements.
- **Two surface phases share an element that no other phase has.** Usually they are two models of one surface. The solver
  then takes the model with the lower energy, can be slow or can fail. GEMS3K shows a warning and does not change the
  calculation. Switch off all but one of the models.

GEMS3K shows each warning once per process. To switch off both warnings, use the section "warnings" of *gems3k-config.json*:

```json
{
    "warnings": {
        "surface-phases": false
    }
}
```

In source code: `GemsSettings::surface_phase_warning = false`. This does not switch off the check. To switch off the
check, set `pa_FixedAmountCheck` to 0.
