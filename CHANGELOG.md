# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- the parameter `dblSubLB`, a global lower bound on the value function of
  each subproblem given to its `BendersBFunction`, by which the master of
  the convex regime is bounded also with the cutting-plane method of
  `BundleSolver` (`intMPStbl` 3); the default `-inf` means none

- the parameter `strPhaseOneBSC`, the BlockSolverConfig of the replicas of
  the phase one, by default that of the subproblems: a replica solved with
  the tolerance of the Solver of its subproblem may find no violation where
  that Solver finds the subproblem infeasible by about that tolerance, and
  then gives no cut and the master stays at the same point

- the combinatorial cut (`int_BDSlv_FeasCut` 2) in the convex regime, the
  vertical linearization of the value function [see
  `BendersBFunction::intNoGood`], whose master Solver has to keep the
  complicating Variable binary (e.g., `BundleSolver` with `intIntVars` 1),
  the value function throwing at a point where they are not; and, in both
  regimes, the subproblems whose Solver gives no dual solution, as a
  mixed-integer one solved by a `:MILPSolver`, on binary complicating
  Variable, whose optimality cut is that of the integer L-shaped method of
  Laporte and Louveaux, which needs `dblSubLB` finite

### Changed

- the parallel parts (the Solver given to the subproblems, the evaluations
  of a round in the MILP regime, the recovery) run on the `Executor` of the
  Solver [see `Solver::executor()`], rather than on threads of their own:
  below the `Executor` of a caller, `intMaxThread` bounds the share taken
  from it, and the Solver of the subproblems take their share of it

- `compute()` lends the identity to the value functions while it writes
  the solution in the `Block` with `eRestoreBlock`, and gives it back, by
  `Solver::LentId` rather than by a guard of its own

- `BendersDecompositionSolver::set_log()` gives the log also to the
  `Solver` of the sub-`Block`s, those of the phase one and of the replica at
  the core point included, by `BendersBFunction::set_inner_log()` of SMS++,
  which gives it also to those registered later at their first `compute()`;
  before, only the master `Solver` had it

- the active lock on the queue of the `Modification` is taken by the
  `FlagLock` of SMS++, which does the same, rather than by a private copy of
  it (`ModLock`)

- breaking: the weight of the Variable of a `Block` is renamed its
  constraints weight [see `Block::set_constraints_weight()`], with no alias
  for the old names: `handles_variable_weight()` is
  `handles_constraints_weight()`

- the master of the convex regime is always a copy of (B), the sub-Block
  of `vintMasterBlock` copied into its root [see `AbstractBlock::mirror()`],
  so that the Modification of the master never reach the other Solver of
  (B), and the duals and the values of the Variable of (B) and of those
  sub-Block are taken back from the copy; `int_BDSlv_FeasCut` 3 gives the
  cut of the phase one before the Farkas certificate, as in the MILP regime,
  `int_BDSlv_Pareto` 1 (Papadakos) gives the master Solver the cut at the
  core point [see `BendersBFunction::set_pareto()`], and the parameters of
  the MILP regime alone (`int_BDSlv_CutType`, `int_BDSlv_MaxRounds`,
  `int_BDSlv_CutNorm`, `dblTRRadius`, `int_BDSlv_Pareto` 2) are refused;
  the convex regime, the default, is the one path of the Solver, and the
  MILP regime stays for the unified cut (`int_BDSlv_Unified`), which is not
  a linearization of a value function

- in the MILP regime a dual solution is given when the master is
  continuous, its duals of the rows of (B) divided by the weight of the
  Objective of (B), as the bounds are, so that a
  `BendersDecompositionSolver` whose subproblem is solved by another one,
  as in the nested Benders form of a `MultiStageStochasticBlock`, gets its
  cut in the right scale; it needs the reformulation kept
  (`int_BDSlv_Restore` 0)


- `intMaxThread` follows the convention of `ThinComputeInterface`: 1, the
  default, and k > 1 are as before, and 0 evaluates the subproblems on one
  thread per core, where it was sequential

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed,
  and 3.30 or later with the static libraries

- in the MILP regime the combinatorial cut is the vertical linearization of
  the `BendersBFunction` of the subproblem, written on the complicating
  Variable that appear in it alone, which are the only ones that have to be
  binary

### Fixed

- `reformulate()`, hence `set_Block()`, dismantles what it has done when an
  exception comes in the middle (e.g., a subproblem with no sense refused
  once the earlier ones are in their `BendersBFunction`, a `Solver` of a
  subproblem that refuses it, the master that cannot be made): the
  subproblems get back their x and their father, the `Solver` attached to
  them are detached and deleted, the value functions and the master made so
  far are deleted, and `set_Block()` leaves the `Solver` without a `Block`,
  deletable; before, (B) kept its rows without the x and the subproblems
  under a `BendersBFunction` that was leaked, which a
  `BlockSolverConfig` deleting the `Solver` would not undo
  (`AbstractBlock_BDS_test` checks it)

- `has_dual_solution()` is false while `get_lb()` is not finite, as it is
  for an infeasible (B) and for a bundle-type master of the convex regime
  that knows no lower bound of the value functions: the `BendersBFunction`
  of a nested Benders decomposition, whose constant is that bound, read the
  dual solution all the same

- the phase one of a subproblem (`int_BDSlv_FeasCut` 3) keeps in the
  `Objective` of its replica the `Variable` of the `Objective` of the root
  of the subproblem, with zero cost: the replica of a nested Benders form,
  solved by a `BendersDecompositionSolver` whose master is a `BundleSolver`,
  had an `Objective` with the slacks alone, and `BundleSolver::set_Block()`
  threw "sparse Lambda mode requires f_lf to cover the full union of active
  variables", since the value functions are active in the copies of the
  stages above too; it happened as soon as a subproblem of a nested
  Benders form was infeasible, which the coupling `u - z <= 0` of
  `get_Benders_form()` never makes it

- `reformulate()`, called by `set_Block()` and `compute()`, `lock()`s (B)
  while it generates its abstract representation, copies it and makes each
  subproblem the inner `Block` of its `BendersBFunction`, which changes the
  father of the subproblem and its rows, and gives it back before the
  `Solver` of the subproblems are attached: all this was done with (B)
  unlocked, and whoever read the `Block` tree under a lock could find a
  half-changed father. `compute()` returns `kBlockLocked` and `set_Block()`
  throws, leaving the `Solver` without a `Block`, if (B) cannot be locked

- the cut loop of the MILP regime, with the ordinary cuts and with the
  unified ones, stops with `kOK` as soon as the master value (without the
  box of the trust region) is within `dblRelAcc` of the best upper bound,
  even if a cut is still violated at the incumbent, and puts the solution
  back to that of the best upper bound, where the value functions are
  evaluated once more: a master whose optimal face is not a single point
  went on for thousands of rounds over incumbents of the same value (the
  unified cuts have an upper bound only from the rounds where their
  separation finds nothing)

- `dismantle()` deletes the `Objective` of the value-function sub-`Block`
  of the convex master, and with it the `BendersBFunction`, the
  `Objective` and the epigraph `Variable` of the MILP master, and the
  `Objective` made for a replica of the phase one that had none, and the
  masters and the replicas are told to delete the lists of the cuts and of
  the rows of the trust region, the slacks and the epigraph row: an
  `AbstractBlock` deletes neither the `Objective` given to it nor a
  container it has not been told how to dispose of, and all of them were
  leaked

- `compute()` holds the mutex of the `Solver` by a `std::unique_lock`, and
  `lock()`s (B) by a `BlockLock`, unless its identity owns it already, as
  `Block.h` asks of a `Solver` that changes its `Block`, while the changes
  of (B) are followed and a stale reformulation is dismantled, and, with
  `eRestoreBlock`, while the solution is written into (B), the
  `BendersBFunction` having its identity lent, and the reformulation is
  dismantled; it returns `kBlockLocked` if (B) cannot be locked. (B) is not
  locked while the reformulation is done, which registers to the
  subproblems their `Solver`, possibly in other threads, nor while the
  master is solved, the `Solver` of the master and of the subproblems
  locking what they solve themselves

- the master of the MILP regime, when it is dismantled, gives (B) back to
  the father it had when it was grafted only if (B) is still in the
  master: whoever has taken (B) meanwhile, as a `LagrangianDualSolver`
  does with its components in between two `compute()`, keeps it, and (B)
  gets the listener of the father it has; before, (B) was taken away from
  there

- in the MILP regime the master passes the `Modification` of (B) to the
  father (B) had, which the Solver above (B) listen to, e.g., in a nested
  Benders decomposition; before, they stopped at the master, which has no
  father. When (B) goes back to its father, it is told whether anyone
  listens to it, which the master Solver, un-registered before, had set to
  no

- the father of (B) and of the subproblems is changed under the lock of the
  `Block`, since whoever changes it in another thread reads it in
  `add_Modification()`

- the subproblems evaluated, attached or solved in parallel run on the
  threads that the process can create, the calling one included, when it
  cannot create all of those that `intMaxThread` asks for
  (`std::system_error`); before, the process ended in `std::terminate()`

- `follow_Block()` takes the active lock on the queue of the
  `Modification` by a scoped lock, which is given back however the scope is
  left, also by an exception

- `BendersDecompositionSolver` keeps in view all the `set_par()` and
  `get_*_par()` of its base, by index and by name, which those it redefines
  hid when it is the static type of the call (e.g.,
  `set_par( "intMaxIter" , 5 )` did not compile)

- in the convex regime the value functions list the x in the order of the
  `LinearFunction` of the Objective of the master, those it does not have
  last, as a `BundleSolver` in its sparse mode requires: in the forms of
  `MultiStageStochasticBlock` the x of a level came in another order, and
  `BundleSolver::set_Block()` threw

- with the reformulation kept (`int_BDSlv_Restore` 0), the convex master,
  a copy of (B), follows the changes of (B) out of the subproblems made in
  between two calls to `compute()` [see
  `AbstractBlock::mirror_forward_Modification()`], and a change it cannot
  follow has the reformulation done again: the copy kept the sides that
  the rows coupling (B) to a master above had at the first call, so that a
  nested Benders decomposition saw the same subproblem at every point and
  gave a wrong value (52.54 against 14.09 in `batch-planning` of
  `MultiStageStochasticBlock`)

- with the reformulation kept (`int_BDSlv_Restore` 0), a subproblem that
  changes in between two calls to `compute()` makes the next one do the
  reformulation again, in the MILP regime and in the convex one with a
  phase one: the cuts of the master and the replicas of the phase one were
  kept, and they were those of the subproblem as it had been, so that the
  master stopped on a wrong value or found no feasibility cut

- in the MILP regime with the Objective of (B) of weight other than 1, the
  upper bound of the log and the serious step of the trust region add the
  excess of the value functions over their epigraph Variable as it is, in
  the scale of the problem as the values of the master, instead of dividing
  it by the weight

- a subproblem stopped by its limits of time or iterations, which may have
  no upper bound to write its cut with, gives no cut in that round and makes
  it `kLowPrecision`, so that the loop goes on with the cuts of the others,
  or ends with the upper bound of the recovery, where before its status
  stopped `compute()` with no upper bound: the Lagrangian dual of a
  subproblem that reaches `intMaxIter` is the case

- in the convex regime, `int_BDSlv_FeasCut` 3 gives each `BendersBFunction`
  its phase one [see `BendersBFunction::set_phase_one()`], whose
  linearization is the feasibility cut when the Solver of the subproblem
  gives no Farkas ray, where before it was ignored; `int_BDSlv_FeasCut` 2,
  which the convex regime cannot honour, is rejected

## [0.4.0] - 2026-11-16

### Changed

- the recovery of `strRecoveryBSC` solves the subproblems at the design in
  `intMaxThread` threads, as a round of the MILP regime evaluates them, in
  both regimes
- a subproblem whose Solver of the recovery stops on its own limits with a
  feasible solution gives its value to the upper bound, instead of failing
  the recovery

### Fixed

- the installed module `smspp.bendersdecompositionsolver` could not be
  imported, since its package gave the interface of the module the target of
  the library by its name in the build tree, which an installed package does
  not have

## [0.3.0] - 2026-11-03

### Added

- the weight of the Objective of a `Block` [see
  `Block::set_objective_weight()`]: the MILP master, in which (B) is a
  sub-Block, gives the epigraph Variable the weight of (B), which as the Block
  of this Solver it does not have, and its bound is divided by it; the phase
  one collects the cost of each Block of the subproblem with its weight; the
  subproblems have theirs through their `BendersBFunction`

- `dblTRRadius` (default 0, i.e., none): with a positive value the
  MILP regime is stabilized by a trust region, a box around a center (where
  the value functions are evaluated first) that moves at the serious steps
  and grows when it is binding there, taken away when no cut is violated,
  so that the value at the end is a lower bound

- `dblCutTol` (default 1e-9, the value it had): how much a cut of the MILP
  regime has to be violated at the incumbent to be added, relative to the
  value of the function it cuts

- the convex regime on a Block that is not an `AbstractBlock`: the master
  is the copy of its abstract representation [see `AbstractBlock::mirror()`],
  in which the value functions are written, and its solution is written
  back into the Variable of the Block

- the makefiles build the C++20 module `smspp.bendersdecompositionsolver`
  when `SMSppMOD` is not empty (e.g., `make SMSppMOD=1`), with clang++ 16
  or later [see `lib/makefile-mod` of SMS++]

- the C++20 module `smspp.bendersdecompositionsolver`
  (`src/BendersDecompositionSolver.cppm`), which exports every name that the
  headers declare at namespace scope and re-exports `smspp`, so that a
  source file can write `import smspp.bendersdecompositionsolver;` in place
  of the `#include` of the headers; it is built with the CMake option
  `SMSpp_BUILD_MODULE`, as the target
  `SMS++::BendersDecompositionSolver_module`

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the subproblems get their `Solver` (which loads each of them) in
  `intMaxThread` threads, as their value functions are evaluated, rather
  than one after the other

- a sub-Block in which no Variable of the master appears is accepted, its
  value function being a constant, instead of stopping the reformulation
  with `std::logic_error`

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

### Fixed

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- the reformulation, when undone, puts back in each coupling Constraint the
  terms of the x with the coefficients they had, kept when they are taken
  out, rather than the opposite of the mapping divided by the weight of the
  x, which a weight of 0 makes infinite

- the reformulation asks the Block for its abstract representation, which
  it needed and which some other Solver of the Block had to have asked for
  before

- in the convex regime the solution of each subproblem is that at the
  solution of the master, the value functions being evaluated there once
  more, rather than that at the last trial point of the bundle-type master

- the upper bound of the MILP regime is the value of the incumbent of the
  master (`get_ub()`) plus the excess of the value functions, no longer its
  lower bound, which a MILP master stopped with a gap leaves below the
  value of the incumbent

- with the feasibility cuts of the phase one (`int_BDSlv_FeasCut` 3) an
  infeasible subproblem whose Solver gives no Farkas certificate stopped
  the run, the certificate being asked for before the phase one; it is now
  asked for only if the cut of the phase one does not cut the incumbent

- the phase one of a subproblem gives its `Function` to the `Objective`
  the replica took from the subproblem, which the replica owns, instead of
  deleting it and setting a new one that nobody deleted

- the loop of the MILP regime ends when the master gives back the incumbent
  of the last round: a cut that the master satisfies only up to its own
  tolerances was found violated again at the same point, added once more and
  the loop never ended (on some CPUs, the barrier of GUROBI on the QP master
  of the SVM batteries); the gap of that last round is what `dblRelAcc`
  judges, `kOK` or `kLowPrecision`

- in the MILP regime each subproblem is given what is left of `dblMaxTime`,
  or its own time limit if that is shorter, as the master already was: the
  time was only checked between rounds, so that a round of subproblems that
  are MILPs (say, a unit commitment) could go on far beyond the limit; the
  Solver of `strRecoveryBSC` is given what is left, too

## [0.2.0] - 2026-10-09

### Added

- with a log attached, the MILP master writes one line per round: the lower
  bound of the master, the best upper bound found so far (the value of the
  incumbent of a round in which every subproblem has one), the cuts added in
  the round and in all, and the time; in the convex regime the log is that
  of the bundle-type master Solver

- `strRecoveryBSC`, the BlockSolverConfig of the recovery of a feasible
  solution, in both regimes: at the end of `compute()` each subproblem is
  solved once more at the design of the master (in the convex regime, the
  best point of the bundle) by the Solver it attaches
  (e.g., a `:MILPSolver`), in additive mode and detached afterwards, and the
  upper bound becomes the cost of the design plus their values. With the
  subproblems solved by a Lagrangian dual, whose values are bounds, the
  upper bound of the cutting-plane loop is not the value of a solution, and
  this gives one, together with its gap to the lower bound

- `int_BDSlv_Pareto 2`, the unified cut separated once per round at the
  incumbent moved by `dbl_BDSlv_ParetoMu` (default 0.1) towards the core
  point, which is the nondominated cut of Sherali and Lunday: the separation
  problem of the static cut has an optimal face with more than one vertex,
  and the step chooses among them with one problem per subproblem, where
  Papadakos takes two; on the four capacity-expansion instances of PyPSA it
  takes the static cut from 42-73 to 24-56 rounds and from 120-201 s to
  93-105 s, the multi-cut standard staying the fastest configuration

- `intMaxThread` of ThinComputeInterface, the number of threads that
  evaluate the subproblems of a round of the MILP regime: the evaluation of one subproblem touches
  nothing but its own sub-Block, Solver and BendersBFunction, so they run
  side by side, each writing its cut into a slot of its own, and the cuts are
  then added to the master one by one in the order of the subproblems, which
  gives the same master, hence the same rounds and cuts, whatever the number
  of threads; 1, the default, evaluates them one after the other as before

- `int_BDSlv_PhaseOneWeights`, the cost of the slacks of the phase one, which
  is the normalization that selects its cut: every slack costing one, as
  before and by default, or the slacks of each coupling row costing the
  inverse of the 2-norm of its coefficients, which makes the cut independent
  of how the rows are scaled, or the one normalization of the literature that
  is an equation over the multipliers rather than a bound on each of them,
  which in the problem the slacks live in is one slack for all the rows in
  place of one per row, entering each of them with the sum of the row the
  mapping writes into its side and the epigraph inequality with one: those are
  the weights of the static cut of Brandenberg and Stursberg, whose property
  is that the cut supports the epigraph, which the cuts of the bound are not
  guaranteed to do. A row that weighs zero is then a row nothing can relax,
  so the separation problem can be empty, and what that says is that no
  subproblem is feasible for any x

- `int_BDSlv_Unified`, which separates one cut for both feasibility and
  optimality, as Cornuejols and Lemarechal, Fischetti, Salvagnin and Zanette
  and Brandenberg and Stursberg do: the epigraph inequality joins the coupling
  Constraint that carry a slack in the phase one, the epigraph Variable enters
  its value function the way the complicating ones do, and the linearization
  in ( x , eta ), asked to be nonpositive, is the cut. Together with it,
  `dbl_BDSlv_EpiWeight`, the cost of the slack of the epigraph inequality,
  whose ratio to the costs of the coupling ones is the normalization of the
  separation problem. Since that normalization bounds the multipliers, a
  separation problem whose costs are far from the scale of the model can miss
  a cut, hence a round that separates none is not believed on its word: the
  value functions are evaluated, which is what leaves the solution of each
  subproblem where it is read from anyway, and the loop ends only if none of
  them is above its epigraph Variable. The ratio cannot be pushed arbitrarily
  far, though: the costs are coefficients of the separation problem, an
  extreme one makes it ill-conditioned, and multipliers that are only
  approximately feasible for its dual give a cut that is only approximately
  valid, which shows up as a master value above the optimum

- the deepest normalization of that same cut, the third value of
  `int_BDSlv_Unified`, as Hosseini and Turner do: what is bounded is not each
  multiplier but the cut they yield, so that among the half-spaces supporting
  the epigraph the one farthest from the incumbent is taken, and there is no
  cost of a slack to choose. A bound on the coefficients of the cut is a bound
  on an image of the multipliers, hence not something the costs of the slacks
  can write; what it is, in the problem those slacks live in, is their
  replacement by a displacement of the master point, the coupling Constraint
  and the epigraph inequality receiving the columns through which ( x , eta )
  reaches their sides and the Objective being the l1 norm of that
  displacement. The value of the separation problem is then how far the
  incumbent is from the epigraph rather than how much the rows are violated,
  and it is empty exactly when a violated row is one that x does not reach,
  i.e., when no subproblem is feasible for any x

- the Pareto-optimal cut of Papadakos is separated for a unified cut too,
  `int_BDSlv_Pareto` having had no effect on it before and having said so
  nowhere: the separation problem is solved at the core point as well as at
  the incumbent, and the cut it gives is added whether or not it is violated,
  it being generated at a point that has nothing to do with the incumbent.
  What it is for is that the separation problem of a unified cut has an
  optimal face with more than one vertex, so which supporting half-space
  comes out depends on the algorithm that solves it, and separating at an
  interior point is what chooses among them. On the instances measured it
  does not pay, the round costing twice what it costs without it

- `int_BDSlv_Restore`, which gives the Block back as it was at the end of each
  compute(): the complicating Variable return to the Constraint they were
  taken out of, with the coefficient and the sides they had, and the master
  the Block was grafted into is disposed of. This is what lets another Solver
  be attached to the same Block, i.e., what a cross-check in a
  BlockSolverConfig is made of; what it costs is the reformulation, paid at
  every compute() rather than once, and the cuts, which are pieces of the
  master and go with it

### Changed

- `set_par()` throws on a nonzero `int_BDSlv_iBCopy`, which is reserved and
  not implemented, instead of ignoring it; `int_BDSlv_Restore` is the way
  to keep (B) intact between calls

- the meta BlockSolverConfig of the subproblems accepts the `"*"` entry for
  the classnames it does not name

- the documentation of the Solver says where the reformulation of the Block
  is done, what the phases of the algorithm are and what each parameter asks
  of it, which the header left to whoever read the code

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

- everything that is not about this Solver alone moves to the test suite of
  the Block it is posed on, where the batches of a Block live: the three
  forms of a two-stage stochastic investment problem, the two Benders
  decompositions of a facility location instance, the two dual
  decompositions of a support vector machine and the unit test of the row
  pruning. What stays here is what tests the Solver itself, on a Block it
  builds out of nothing, so that the module knows of no other module than
  the Solver its master and its subproblems need

- the module has no test of its own left: the validation on a two-stage
  linear program written as an `AbstractBlock` needs a `BundleSolver` for
  the master and a `:MILPSolver` for the subproblems and the reference,
  neither of which is a dependency of the module, hence it moves to the
  suite `tests/SMS++/AbstractBlock` of the umbrella, with its
  configurations, and the pipeline builds the module alone and has no test
  stage

- taking the complicating Variable out of the Constraint of a subproblem, and
  putting them back, issues no Modification: the Solver of the subproblem is
  attached after the reformulation and reads it as it is then, while a Solver
  of the Block that was there before would be told of a change that is undone
  before anything is asked of it, and would rebuild its model out of the two
  halves of it. What the Modification did besides telling, i.e., the
  registration of the Constraint among the ones the Variable is active in, is
  now done explicitly

### Fixed

- `dblMaxTime` limits a whole call to `compute()`, which ignored it: the
  master gets what is left of it (or its own limit, if shorter), the loop of
  the MILP regime stops with `kStopTime` at the first round that finds the
  time over, and `get_elapsed_time()` is the time since the call began
  rather than that of the last solution of the master

- with `int_BDSlv_Restore` 1 the solution is written into the Variable of
  the Block at the end of `compute()`, before the master and the
  subproblems are disposed of, and `has_var_solution()` still answers for
  it: it used to answer false, the Solver that held the solution being gone

- a subproblem solved to less than the accuracy asked (`kLowPrecision`) no
  longer stops the Solver: its cut is taken, as the value of a master solved
  to low precision already was, and the result is then at most
  `kLowPrecision`; the other statuses of a subproblem (a limit reached, an
  error) still stop it and are returned

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- in the MILP regime a cut is violated when its value at the incumbent is
  above the epigraph Variable, rather than the value of its subproblem: a
  subproblem Solver that is not exact, e.g., a Lagrangian dual, gives a value
  above the cut, which was then found violated again at the same incumbent
  at every round, and the loop never ended; it now stops with the master
  value as lower bound and the values at the incumbent as upper one
  (`get_ub()`), and returns `kLowPrecision` when they are farther apart than
  `dblRelAcc` (default `1e-6`), which is now read. With exact subproblems the
  cuts, the rounds and the bounds are the ones they were

- the Solver that `str_Bsub_BSCfg` attaches to the subproblems (and to the
  replicas of their phase one) are recorded, detached and deleted when the
  reformulation is dismantled, before the subproblems are given back; they
  were left attached, so that a `LagrangianDualSolver` solving a subproblem
  kept its sub-Block in its `LagBFunctions`, and the first Modification of
  one of them after the `BendersDecompositionSolver` had gone reached a
  `LagBFunction` that was no longer there

- the pipeline runs the test of this module: the job configured the build with
  this module alone, while the test is built only when a master `Solver`
  (`BundleSolver`) and a subproblem one (a `:MILPSolver`) are there as well, so
  it was never compiled and the job was running the tests of the core instead.
  The test now carries the label of the module and the job selects by label

- the phase one minimized the violation of the coupling Constraint *plus the
  cost of the sub-Block of the subproblem*: the Objective of a Block is the
  sum of its own and of those of the Block it is made of, while only the one
  of the root of the replica was replaced by the total violation. On a
  subproblem that is itself a tree, which is the common case, the phase one
  was therefore measuring something else, and its cut could be invalid. The
  replica is now walked, every Objective in it is emptied, and their sum is
  what the unified cut writes its epigraph inequality with

- a sub-Block with no Objective, or whose Objective has no sense, is rejected
  instead of yielding cuts with the wrong sign: the sign of the linearization
  of a value function is read off the sense of the Objective of the
  subproblem

- the phase one never gave its cut: its slacks were added to the coupling
  rows without issuing the Modification, and a Constraint registers itself
  with a Variable coming in only when it receives it, so that a Solver
  building its model by columns, as the :MILPSolver do, left the slacks out
  of the rows. The phase one was then infeasible at every x, and every
  infeasible subproblem was silently cut away by the Farkas certificate
  instead. The test now checks the phase one on an instance whose infeasible
  subproblems have more than one extreme ray, where its cut differs from the
  certificate

## [0.1.1] - 2026-09-13

### Fixed

- the master needs the least numerical care of GUROBI, not none of it, and
  the residual is declared

## [0.1.0] - 2026-09-12

### Added

- initial scaffold of the BendersDecompositionSolver module: CDASolver
  interface, parameter handling and the skeleton of the reformulation and of
  the master cut loop

### Changed

- the replica of the subproblem that the phase one of the feasibility cut
  works on is the copy of its abstract representation that the Block makes of
  itself [see `AbstractBlock::mirror()`], rather than one assembled here out
  of the pieces this Solver knows how to read: the copy keeps the shape of
  the groups, the fixings and the Constraint that are not linear rows, and
  says what it could not reproduce instead of dropping it in silence

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

[Unreleased]: https://gitlab.com/smspp/bendersdecompositionsolver/-/compare/0.4.0...develop
[0.4.0]: https://gitlab.com/smspp/bendersdecompositionsolver/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/bendersdecompositionsolver/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/bendersdecompositionsolver/-/compare/0.1.1...0.2.0
[0.1.1]: https://gitlab.com/smspp/bendersdecompositionsolver/-/compare/0.1.0...0.1.1
[0.1.0]: https://gitlab.com/smspp/bendersdecompositionsolver/-/tags/0.1.0
