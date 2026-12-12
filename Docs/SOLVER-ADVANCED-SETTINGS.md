# GEMS3K 5.3.2 — advanced settings

These settings are for tests. Keep them at the default value. For the user settings, see the
[options guide](SOLVER-OPTIONS-GUIDE.md#settings).

Each setting here switches a correctness fix on or off, switches a speed tuning on or off, or sets an
internal limit. They are separate so that you can test each mechanism alone. A project file keeps one of them
only if its value is not the default. GEMS3K reads all of them.

The [Glossary](GLOSSARY.md) explains the special words.

| Setting | Default | What it does |
|---|---|---|
| `pa_OptimaFinish` | 1 (on) | Optima can stop just short of convergence. Then a final step finishes the job on the phases that Optima found. The final step uses the exact derivatives of the activity model, if the model gives them. |
| `pa_OptimaTpdAccept` | 1e-6 (on) | Accepts a result that is not fully converged when a direct check shows that no missing phase must be present (within this tolerance). |
| `pa_OptimaStallWindow` | 100 (on) | Stops a calculation that does not improve for this number of iterations. A new try can then start sooner. |
| `pa_OptimaLineSearch` | 1.5 | A step can make the result worse by more than this factor. Then the solver tries a shorter step. |
| `pa_OptimaLSStallEscape` | 10 (on) | Shorter steps can fail this number of times in a row. Then the solver takes one full step to get out. |
| `pa_OptimaLSRejectWorse` | 0 (off) | If a shorter step does not help, the solver uses the full step. |
| `pa_OptimaCgSeed` | 1e-6 (on) | A better start for a new try with a cold start. It uses the phases that are likely to be stable. |
| `pa_OptimaPreSolveFirstIters` | 6000 | Sets the iteration limit for each pass of the reduced first solve. The solver stops a pass that does not progress. |
| `pa_OptimaEarlyStabilityAt` | 0 (automatic) | Lets Optima find early that a phase must disappear. Without it, the phase becomes smaller slowly. |
| `pa_OptimaDcFloor` | 0 (automatic) | Sets the smallest amount that Optima can represent for an absent species. The value 0 takes `pa_DHB`, but not more than 1e-10. |
| `pa_OptimaFloorFit` | 1e-13 (on) | An element can have less material than its species need at the floor amount. Then Optima lowers the floor so that all these species fit in the mass-balance tolerance of that element. The floor does not go below this value. A floor that is already lower stays as it is. |
| `pa_OptimaHelperTol` | 1e-8 (on) | An Optima call that serves the GEMS3K IPM solver (its finish, its rescue, the Optima leg of HOP and SHP) converges at least to this tolerance, also when `pa_OptimaTol` is larger. The value 0 uses `pa_OptimaTol` for all Optima calls. |
| `pa_PhaseHessianFloor` | 0.01 (on) | Keeps the curvature of mixed phases in a good range. |
| `pa_OptimaFDHessian` | 1 (on) | Calculates a more exact curvature for non-ideal phases. This costs more time. |
| `pa_OptimaFDHessianDelay` | 0 | Uses the cheaper approximate curvature for this number of first iterations. |
| `pa_OptimaMoleFracHessian` | 0 (off) | Uses a more exact curvature for ideal mixed phases. |
| `pa_OptimaFastRises` | 10 (on) | The quick first try of a cold-start calculation stops after this number of steps where the energy goes up by more than 1 %. The full calculation then runs. |
| `pa_OptimaFastCollapse` | 1000 (on) | The quick first try stops at once when its energy grows to more than this number of times its start value. |
| `pa_OptimaFrozenCut` | 20 (on) | Stops a calculation when its energy and error do not change at all for this number of iterations. The finishing step and the new tries then take over. |
| `pa_OptimaTailStop` | 100 (on) | Stops a calculation when its energy does not change for this number of iterations and the remaining error is only on trace amounts. The solver checks the stop point for phase stability. If the check passes, the solver takes the point as the result. |
| `pa_OptimaTailStopWarm` | 10 (on) | The same, for a warm calculation (SOP, SHP). |
| `pa_OptimaTailTraceTpd` | 1 (on) | When the solver takes a stop point as the result, it also checks a mixed solid with only a trace amount for phase stability. If that solid can form, the stop point is not the result. 0 = it checks only a mixed solid that is absent. |
| `pa_OptimaTailDryOnly` | 4 (on) | Sets where the tail stop acts. 0 = in every calculation. 1 = only after the water phase was taken out. 2 = also in a warm calculation with errors only on vanished solid solutions. 3 = as 2, also in a cold calculation. 4 = as 3, and the solver also holds the vanished phases after a phase-selection calculation. |
| `pa_OptimaWaterKeep` | 2 (on) | The value 1: the solver keeps a converged result when the new try with more water fails. |
| `pa_OptimaDryTrapStall` | 1 (on) | Concentrated brines. In the new calculation after the water ran out, a stage that the stall check stopped is a failed stage. 0 = only the result of the stage counts. |
| `pa_OptimaWaterGuard` | 1 (on) | Concentrated brines. After the water ran out, the solver starts again from the last iteration before the water fell. In this calculation, a term with this weight keeps water in the system. Then the solver calculates once more without the term. 0 = off. |
| `pa_OptimaWaterGuardEarly` | 1 (on) | Concentrated brines. When one step removes most of the water, the solver stops this calculation as soon as the water is 100 times less than before. Then it starts the water guard at once. 0 = the solver waits for the check after 100 iterations. |
| `pa_OptimaLowRankSolve` | 1 (on) | Optima modes. In each iteration, the solver splits the matrix into its diagonal and a small number of columns, and solves a small system. This is faster for large aqueous phases. The results do not change. 0 = the solver uses the full matrix. |
| `pa_OptimaSnapLeaving` | 2 (on) | In a warm restart, a species that goes to zero can limit the step many times in a row. After this number of steps, the solver puts the species on its floor. The species then does not become smaller a little at a time. |
| `pa_OptimaFastFirst` | 60 (on) | A cold-start calculation (AOP) first tries a quick solve that takes full steps. If the quick solve does not end well, the normal calculation runs from the same start. If the quick solve ends OK and the normal calculation still runs, GEMS3K keeps the result with the lower energy. |
| `pa_OptimaFastFrozen` | 3 (on) | The quick first try stops when this number of steps in a row change almost nothing. |
| `pa_OptimaFastDiverge` | 10 (on) | The quick first try stops when its energy jumps far above the start and its error does not improve by this factor. |
| `pa_OptimaColdLevel` | 1 (on) | If the reduced first solve is not used, a cold-start calculation starts from a simple energy-minimising estimate. Two copies of one solid solution start at different compositions. |
| `pa_OptimaLevelStart` | 1 (on) | For systems with only solids and other mixed condensed phases, a cold-start calculation first finds which mixed phases form and what their compositions are. It then starts from that result. |
| `pa_OptimaPreSolveSeed` | 1 (on) | The first pass of the reduced first solve starts from the simple energy-minimising estimate. If a pass needs more than 300 steps, the solver drops the reduced first solve for that calculation. |
| `pa_OptimaEmptyPreSolveSkip` | 1 (on) | The reduced first solve can find no usable set of species in a calculation. Then the new tries of that calculation do not use it. |
| `pa_OptimaCapNudges` | 3 (used only with `pa_OptimaCallCap`) | Sets how many times the solver repeats a calculation that hit its cap. Each repeat changes the amounts by a very small amount. |
| `pa_OptimaFinishFirst` | 1 (on) | After a stuck calculation fails, the solver first runs the finishing step on the point where the calculation stopped. It keeps that result if no phase tends to form. |
| `pa_OptimaCollapseCheck` | 1 (on) | When the solver checks a result, it judges a phase that disappeared by its pure species. A phase that must come back is then not accepted as correctly absent. A pure solid below the presence limit (`pa_DS`) is judged by its chemical potential. A water phase that has almost vanished is judged as absent. |
| `pa_OptimaTpdVeto` | 1 (on) | The direct check that accepts a result that is not fully converged (`pa_OptimaTpdAccept`) cannot overrule the phase stability check. This is for a mixed phase that the direct check cannot test, for example a water phase that disappeared. |
| `pa_OptimaTwinReadmit` | 1 (on) | The solver can switch off a mixed phase because a second copy of it took over. After the calculation, the solver tries that phase again if the phase stability check says that it must form. |
| `pa_OptimaTwinLabel` | 2 (on) | Two copies of one solid solution can be present at two different compositions. After an Optima calculation, each composition goes into the copy whose major end-members (class M) it holds most. This is done only when the two copies have the same species, standard energies, limits and mixing parameters. G does not change. 0 = off. The value 2: the solver also does this when only one copy is present. |
| `pa_OptimaFloorCurvature` | 3 (on) | Uses the exact curvature of the logarithm term for each species in a mixed phase. The numerical estimate is too low for very small amounts. |
| `pa_OptimaEmptySolvent` | 1 (on) | If the water in a cold-start calculation is at or below its minimum amount, the solver adds water. This is the case when the dissolved amounts are larger than the water. |
| `pa_OptimaDryRetry` | 0 (off) | A calculation can end with almost no liquid water while the bulk can form much more. Then the solver solves again from a start that first puts hydrogen and oxygen into water. |
| `pa_OptimaFastAcceptCut` | 1 (on) | The quick first try (`pa_OptimaFastFirst`) can use all its iterations and still end OK. |
| `pa_OptimaLevelFinish` | 1 (on) | The leveled start of a cold-start calculation can hold mixed phases. Then the finishing step first runs on that start. |
| `pa_OptimaFinishStall` | 15 (on) | The finishing step stops after this number of steps without progress. |
| `pa_OptimaFinishSkip` | 1e-6 (on) | Optima can finish with some species at trace level. The final step then does not run if those species are already at their best amounts. The check compares their energy slopes with this value. 0 = off. |
| `pa_SitWaterActivity` | 1 (on) | SIT aqueous model. The activity of water comes from the SIT osmotic coefficient, as in the NEA TDB guidelines. 0 = ideal water (mole fraction), as in versions before 5.4. |
| `pa_DaviesWaterActivity` | 1 (on) | Davies aqueous model. The activity of water uses the term that agrees with the activity coefficients of the ions (Gibbs-Duhem). 0 = the term of versions before 5.4. |
| `pa_SitNeutralSelf` | 1 (on) | SIT aqueous model. A coefficient of a neutral species with itself is used, as in the Pitzer model. 0 = it is not used. |
| `pa_SitMolalScale` | 1 (on) | SIT aqueous model. The activities of the dissolved species are on the molality scale, as in the NEA TDB guidelines and in the Pitzer model. 0 = the asymmetric convention of the other aqueous models, as in versions before 5.4. |
| `pa_SystemWaterMass` | 1 (on) | Aqueous models. The activity models use the molar mass of water from the system data, as the molalities do. 0 = the constant 18.01528 g/mol, as in versions before 5.4. |
| `pa_OptimaLSWarmTrials` | 5 (on) | On a warm calculation (SOP, SHP), the line search tries at most this number of step lengths. |
| `pa_OptimaPartialPivLU` | 80 (on) | Optima uses a faster method for its linear equations when there are at least this number of equations. |
| `pa_OptimaFDPureSkip` | 1 (on) | The solver sets the curvature of a pure phase to exactly zero. It does not do an activity calculation. |
| `pa_OptimaTraceRespread` | 1 (on) | After the calculation, an element that only the floor amounts of its species hold gets its real amount back. |
| `pa_TpdStrongBasins` | 4 (on) | Both solvers: the thorough check of whether a mixed phase can form tries each start composition one time. |
| `pa_LogBarrierTau` | 1e-16 | A very small numerical push that keeps pure minerals away from exactly zero. |
| `pa_ColdRetryNudges` | 4 (on) | If a cold-start calculation (AIA) fails, the solver tries again up to this number of times. Each try uses a composition that is changed by a very small amount. The solver then finishes at the exact composition. |
| `pa_IpmStallWindow` | 30 (on) | Stops when the energy and the composition do not change for this number of iterations. |
| `pa_IpmAugmentedKKT` | 2 | Sets how the solver solves the equations of each step. |
| `pa_MbReproject` | 1 (on) | A final touch-up that makes the element totals agree exactly. |
| `pa_PSTALL` | 1 (on) | Lets the mass-balance step stop early when it does not improve. |
| `pa_MbClassRule` | 0 (off) | Checks the totals of major elements in absolute terms. It checks the totals of trace elements in relative terms. The value is the trace/major ratio. |
| `pa_FilloutBudget` | 0 (off) | Limits how much the start guess can change the element totals. The limit is a fraction of the amount of each element. |
| `pa_StabTPD` | 1 (on) | Reports, in the diagnostic trace only, if a mixed phase that is not in the result must be there. |
| `pa_IpmNoProgress` | 500 (on) | Needs a build with Optima. The GEMS3K IPM solver stops if the energy does not improve for this number of iterations. |
| `pa_HopLegCap` | 1500 (on) | HOP and SHP without a pH or Eh target. The Optima part stops after this number of steps. If its point passed the acceptance test and has a lower G, HOP keeps it. If not, the GEMS3K IPM result is reported as OK. 0 = off. |
| `pa_HopAcceptRepair` | 1 (on) | HOP and SHP. The Optima part can correct a small element-balance error before its acceptance test. 0 = off. |
| `pa_HopNoProgTargets` | 1 (on) | HOP and SHP. The no-progress stop (`pa_IpmNoProgress`) of the GEMS3K IPM part also works with a pH or Eh target. 0 = off. |
| `pa_HopPHAgree` | 0.05 (on) | HOP and SHP. An Optima result with an extreme pH is kept when the GEMS3K IPM result has a pH within this value. 0 = off. |
| `pa_OptimaPolishGiveUp` | 10 (on) | Optima. The short solve after the Optima finish stops when its optimality error does not halve in this number of steps. The finish result is then kept. 0 = off. |
| `pa_IpmWarmMbrOptima` | 1 (on) | GEMS3K IPM solver, warm start. When the mass balance refinement fails after a phase change, Optima continues from that state. A cold start follows only if Optima also fails. 0 = off. |
| `pa_WarmFloorSeed` | 2 (on) | GEMS3K IPM solver, warm start after an Optima result. Optima gives 0 to some absent species. The warm start gives these species their floor amount again. 2 = a pure phase far from saturation (stability index -1 or lower) starts at 0. 1 = all these species get their floor amount. 0 = no species gets it. |
| `pa_IpmTraceSolidWeight` | 1e-5 (on) | GEMS3K IPM solver, warm start. A pure solid in a trace amount that still tends to grow gets the weight of this fraction of the system. Then the solver brings it to saturation. The setting does not apply to solutions and solid solutions. 0 = off. |
| `pa_IpmWaterLost` | 1 (on) | GEMS3K IPM solver, phase check. The aqueous phase can lose its water at a wrong answer. If liquid water would form, the phase check puts the aqueous phase back. 0 = off. |
| `pa_AqActivityPrimal` | 1 (on) | GEMS3K IPM solver. Sometimes the activities from the solver do not agree with molality times activity coefficient. Then the activities and the pH come from the amounts. 0 = off. |
| `pa_PsscLimitBounds` | 1 (on) | GEMS3K IPM solver. The phase check also tests a phase with amount limits, if its species can be above zero. A lower limit above zero makes an absent phase form. Inserted amounts stay within the limits. 0 = off. |
| `pa_IpmMolalEnergy` | 1 (on) | GEMS3K IPM solver. For an aqueous phase on the molality scale (Pitzer, SIT), the step-length search uses the Gibbs energy of that scale. The convergence test is then 10 times tighter. 0 = off. |
| `pa_OptimaIdealExact` | 1 (on) | Optima solver. A present ideal solid solution or ideal gas mixture gets its exact Hessian column. Finite differences are not used for it. 0 = off. |
| `pa_OptimaSolutionSecant` | 1 (on) | Optima solver. An end-member near zero in a solid solution with exact derivatives gets its Hessian column from the model of its phase only. A full activity calculation is not used for it. 0 = off. |
| `pa_IpmTraceSolidStop` | 1e-5 (on) | GEMS3K IPM solver. The solve stops only when every present pure solid that tends to grow has log10 SI below this value. The amount of the solid does not matter. 0 = off. |
| `pa_FixedAmountCheck` | 1 (on) | All modes. When the lower limits of the species need more of an element than the bulk composition contains, the call stops at once with an input error. 0 = off. |
| `pa_NativeRescueCap` | 2000 | GEMS3K IPM solver. When it stops without progress, the first Optima attempt gets this step limit. The limit is never below `pa_NativeOptimaFinish`. 0 = `pa_NativeOptimaFinish`. |
| `pa_OptimaStallNetFloor` | 1000 | Optima. The smallest step limit of the last solve after a stall. `pa_OptimaStallNetFactor` sets the limit as a multiple of the stall step. |
| `pa_OptimaNetDefer` | 1 | Optima part of an AIA or SIA call in a system without an aqueous phase. The last solve after a stall runs only in a second try of the call. The second try runs only when the call fails. 0 = off. |
| `pa_OptimaStallReseed` | 1 | Optima, cold start. When the first solve stalls, the solver tests the solid solutions for a better composition. A solid solution that holds almost nothing and lowers G at another composition gets material at that composition. Then the solve runs again. 0 = off. |
| `pa_OptimaTwinProbe` | 50 | Optima, cold start. The system has no aqueous phase and two non-ideal solid solutions with the same end-members. The first solve stops at this step for the test of `pa_OptimaStallReseed`. 0 = off. Use it only with `pa_OptimaStallReseed` on. |
| `pa_IpmLevelStart` | 2 (on) | A cold-start calculation (AIA) on a system without aqueous, gas or sorption phases starts from the leveled solution. This is a linear calculation with the mixed phases at their best compositions. |
| `pa_IpmQrSortPivot` | 100 (on) | A step with at least this number of active species uses a faster and more accurate method for its equations. |
| `pa_RescueWalkSteps` | 8 | Sets the number of equal steps in the walk from the previous result to the new composition. |
| `pa_RescueBudget` | 100000 (on) | The rescue (`pa_FailRescue`) skips steps 1 to 4 after the call has used this number of iterations. The count includes the first attempt and both solvers. Step 5, the other solver, still runs one time. 0 = no limit. |
| `pa_OptimaStallNetFactor` | 5 (on) | After a stall, Optima solves one more time with the stall check off. This last solve gets at most this number times the iterations of the solve that stalled, and at least 2000. 0 = the normal limit. |
| `pa_IpmTwinSplit` | 1e-6 (on) | After a warm GEMS3K IPM calculation, two copies of one solid solution can keep one composition where they should split into two phases. The solver then tests that composition. If a split is lower by more than this value (RT per mole), the calculation is solved again from a cold start. 0 = off. |
| `pa_PhaseSmoothing` | 1 (on) | The GEMS3K IPM solver damps the change of the non-ideal corrections of a solid or melt solution between iterations by 1/(1 + sum of x·\|ln γ\|). It damps a species only when its correction changes direction; a steady change is not damped. The aqueous, sorption and polyelectrolyte phases keep the `pa_AG` / `pa_DGC` rule. 0 = the `pa_AG` / `pa_DGC` rule for every phase. |
| `pa_IpmBalanceStep` | 3 | After each step, the GEMS3K IPM solver adds a small correction that restores the mass balance. 2 = the correction is solved on its own, with each element scaled to the same size; a species below 1e-10 of its phase gets no correction, except when only such species hold an element. A pure phase, or a phase that holds below 1e-10 of each of its elements, gets no correction while the step makes it smaller. If nothing in the system fixes the redox state and each element has one valence in all species (no H2 or O2), the hydrogen balance follows from the oxygen and charge balances. 3 = as 2, but only after a step that leaves the balance outside its tolerance. 1 = the correction uses the equations of the step. 0 = off. |
| `pa_PsscCleanupBudget` | 3 | Phase selection can raise a species of a present mixed phase that was set to zero. 3 = as 2, and a present pure phase that stays oversaturated and is limited by a trace element gets that element from its dissolved species, up to saturation. 2 = all raises of one pass together use at most the amount of each element that the system has, and a species is not raised when its estimated mole fraction is above 1. 1 = each raise can use the full amount of each element. 0 = a fixed raise. |
| `pa_DcMinMolecule` | 0 (off) | On a cold start (AIA), the GEMS3K IPM solver removes a species only when it is less than one molecule in real moles. Without this setting, the limit is `pa_DcMin`. Use it together with `pa_IpmBalanceStep`. 0 = off. |
| `pa_IpmJumpAhead` | 0 (off) | Two successive steps of the GEMS3K IPM solver can point in the same direction and become shorter at a steady ratio. Then the solver tries a longer step in that direction. It keeps the longer step only if the energy becomes lower and the mass balance does not become worse. 1 = on. |
| `pa_OptimaJumpAhead` | 1 (on) | Two successive steps of the Optima solver can point in the same direction and become shorter at a steady ratio. Then the solver tries one longer step. It does not try the step if an amount would go past its limit. It keeps the step only if the error becomes smaller. 0 = off. |
| `pa_TracePolish` | 1e-5 (on) | After the GEMS3K IPM solver stops, the solver calculates each trace element again. A trace element has less than this fraction of the total amount in the system. The potentials of all other elements stay fixed. A pure solid of the element can limit its potential at saturation. The solver keeps the result only if the energy does not increase. The mass balance must also stay within its tolerance, or not become worse than before. A dissolved species that the input switches off stays at zero. Each phase must stay dilute in the trace species. 0 = off. |
| `pa_IpmWarmAbsent` | 1 (on) | After a warm GEMS3K IPM calculation, the solver checks each absent solid solution with its exact stability index. If a phase should form, the calculation starts again cold. A phase that the input holds at zero is not checked. 0 = off. |
| `pa_IpmFullStep` | 1e-4 (on) | Near the solution, the GEMS3K IPM solver takes the full step and does not search for the step length. The solver does this when its convergence criterion is below this value. If an amount limits the step, the solver searches for the step length as usual. 0 = off. |
| `pa_IpmKktCond` | 3e9 (on) | With `pa_IpmAugmentedKKT` > 0, the GEMS3K IPM solver first makes the small normal-equation system of each step. If its condition estimate is below this value, the solver uses that solution. Otherwise it uses the augmented solve. 0 = always the augmented solve. |
| `pa_NativeOptimaFinish` | 500 (on) | Needs a build with Optima. A solid can be left out or be in a trace amount and still tend to form. Then Optima finishes the result. The solver keeps the new result only if it is better. The calculation can stop at its iteration limit, or it can fail to solve its equations. Then Optima finishes it from the point where it stopped. A dissolved species can also have an activity that differs from its molality times its activity coefficient by more than 0.01 in log10. Then Optima also finishes the result. |

## Removed settings

Project files can still contain these names, so existing files load without change. The names have no effect:
`pa_LpDualFillout`, `pa_OptimaLSWindow`, `pa_IpmLoopTweaks`, `pa_OptimaFDDiagFloor`, `pa_MbPivotSplit`,
`pa_OptimaPhaseCompaction`, `pa_OptimaReadmitSeed`, `pa_MbTrendPhaseDecay`, `pa_OptimaMaxStepRatio`,
`pa_GAR`, `pa_GAH`.
