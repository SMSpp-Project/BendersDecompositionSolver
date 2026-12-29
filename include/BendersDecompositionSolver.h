/*--------------------------------------------------------------------------*/
/*------------------- File BendersDecompositionSolver.h --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the BendersDecompositionSolver class, which implements the
 * Solver interface, in particular in its CDASolver version, automating the
 * Benders decomposition of a block-structured problem: the "complicating"
 * (first-stage) Variable are kept in a master problem, while each sub-Block
 * is projected out into its value function, represented by a BendersBFunction
 * that produces the corresponding Benders (optimality and feasibility) cuts.
 *
 * The user is assumed to be familiar with the algorithm: refer to
 *
 *  W. van Ackooij, A. Frangioni, W. de Oliveira "Inexact Stabilized Benders'
 *  Decomposition Approaches, with Application to Chance-Constrained Problems
 *  with Finite Support" Computational Optimization and Applications 65(3),
 *  637 - 669, 2016
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#COAP15
 *
 * for the stabilized (and possibly inexact) variant of the method, in which
 * the master problem is solved by a bundle-type approach, and to
 *
 *  D. Baena, J. Castro, A. Frangioni "Stabilized Benders Methods for
 *  Large-scale Combinatorial Optimization, with Application to Data Privacy"
 *  Management Science 66(7), 3051 - 3068, 2020
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#ManSci18
 *
 * for the case in which the master problem is a (stabilized) combinatorial
 * problem, solved as a MILP with Benders cuts added as lazy constraints. The
 * Pareto-optimal cuts are those of
 *
 *  T.L. Magnanti, R.T. Wong "Accelerating Benders Decomposition: Algorithmic
 *  Enhancement and Model Selection Criteria" Operations Research 29(3),
 *  464 - 484, 1981
 *
 * in the one-step form of
 *
 *  N. Papadakos "Practical Enhancements to the Magnanti-Wong Method"
 *  Operations Research Letters 36(4), 444 - 449, 2008
 *
 * the no-good cut on the binary complicating Variable is the weakest form
 * of the combinatorial Benders cuts of
 *
 *  G. Codato, M. Fischetti "Combinatorial Benders' Cuts for Mixed-Integer
 *  Linear Programming" Operations Research 54(4), 756 - 766, 2006
 *
 * which restrict it to the Variable of a minimal infeasible subsystem, and
 * the optimality cut of a subproblem that gives no dual solution, on binary
 * complicating Variable, is that of the integer L-shaped method of
 *
 *  G. Laporte, F.V. Louveaux "The Integer L-Shaped Method for Stochastic
 *  Integer Programs with Complete Recourse" Operations Research Letters
 *  13(3), 133 - 142, 1993
 *
 * and the reason why a feasibility cut is normalized, i.e., that which of the
 * many cuts a given infeasibility offers is selected is a matter of the
 * normalization imposed on the certificate, is discussed in
 *
 *  M. Fischetti, D. Salvagnin, A. Zanette "A Note on the Selection of
 *  Benders' Cuts" Mathematical Programming 124(1-2), 175 - 182, 2010
 *
 * a broad survey of all this being
 *
 *  R. Rahmaniani, T.G. Crainic, M. Gendreau, W. Rei "The Benders
 *  Decomposition Algorithm: A Literature Review" European Journal of
 *  Operational Research 259(3), 801 - 817, 2017
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __BendersDecompositionSolver
 #define __BendersDecompositionSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "AbstractBlock.h"

#include "BendersBFunction.h"

#include "CDASolver.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "UpdateSolver.h"

#include <chrono>

#include <list>

#include <map>

#include <memory>

#include <unordered_set>

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BendersDecompositionSolver --------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// CDASolver automating the Benders decomposition of a Block
/** BendersDecompositionSolver is a CDASolver that, attached to a suitably
 * structured Block (B), automatically constructs and solves its Benders
 * decomposition: the "complicating" (first-stage) Variable of (B) are kept in
 * a master problem, while the Variable of each sub-Block are projected out,
 * the resulting value function being represented by a BendersBFunction that
 * produces the corresponding Benders cuts.
 *
 * The Block (B) is assumed to have the following structure:
 *
 * \f[
 *  (O) \quad \min / \max \{\, d( x ) + \sum_{k \in K} c^k( y^k ) :
 *                 x \in X \,,\, ( x , y^k ) \in Z^k \,,\, k \in K \,\}
 * \f]
 *
 * where:
 *
 * - x are the "complicating" (first-stage) Variable; they are the
 *   ColVariable of the root (B) itself, which plays the role of the *master*;
 *
 * - d( x ), together with the (first-stage) Constraint X over x, is the
 *   Objective and the Constraint of the root (B);
 *
 * - each sub-Block (B^k), \f$ k \in K \f$, is a *subproblem*: it has its own
 *   Variable y^k, its own Objective c^k( y^k ) and its own (second-stage)
 *   Constraint; it is coupled to the master only through the appearance of
 *   (some of) the x in (some of) its Constraint, i.e., Z^k is described by
 *   Constraint of the form l^k <= F^k x + E^k( y^k ) <= u^k . A sub-Block
 *   where no x appears (F^k = 0) is allowed: its value function is then a
 *   constant, which its first cut gives whole.
 *
 * By projecting out y^k, (O) is reformulated as
 *
 * \f[
 *  (O') \quad \min / \max \{\, d( x ) + \sum_{k \in K} v^k( x ) :
 *                  x \in X \,\}
 * \f]
 *
 * where the value function of the k-th subproblem
 *
 *  v^k( x ) = min / max { c^k( y^k ) :
 *                         ( l^k - F^k x ) <= E^k( y^k ) <= ( u^k - F^k x ) }
 *
 * is exactly what a BendersBFunction represents: the active Variable of the
 * BendersBFunction are the x, and the affine mapping x -> F^k x is injected
 * into the right-hand side of the coupling Constraint of (B^k). Each v^k() is
 * a convex (for minimization) C05Function whose linearizations are the
 * Benders optimality cuts (when the subproblem is bounded) and feasibility
 * cuts (Farkas certificates, when the subproblem is infeasible); these are
 * produced by BendersBFunction through the standard C05Function interface.
 *
 * BendersDecompositionSolver therefore does NOT re-implement the cut
 * generation, which lives in BendersBFunction. Its job is the *automation*
 * layer:
 *
 * 1. take the complicating Variable x and the subproblems as the two
 *    vector-of-int parameters say [see vintMasterBlock and vintMasterVars],
 *    the same Block admitting many Benders reformulations and which one is
 *    wanted being a choice of whoever poses the problem rather than something
 *    that can be read off it; find, in each subproblem (B^k), the Constraint
 *    that are linear in x, strip the F^k x term from them (recording F^k) and
 *    build one BendersBFunction v^k( x ) per subproblem;
 *
 * 2. assemble an internal master Block representing (O') and solve it;
 *
 * 3. map the optimal x back to (B), together with the y^k recovered from the
 *    last solution of each subproblem.
 *
 * Two regimes are supported for how the master (O') is solved, selected by
 * the int_BDSlv_Regime parameter. The convex one is the default and the
 * one path of the Solver: the cutting-plane method of Kelley is a
 * BundleSolver with no stabilization and the primal master (intMPStbl 3,
 * intMPPrimal 1), the trust region one with intMPStbl 4, the single cut the
 * aggregation of the components, and the Pareto-optimal cut of Papadakos
 * and the phase one are given there as well [see cut_strengthening_type and
 * feasibility_cut_type], and so are the no-good cuts on binary x, which
 * the value function gives as its linearizations [see
 * BendersBFunction::intNoGood]. The MILP regime is still there for what a
 * value function cannot give to its master Solver, i.e., the unified cut,
 * which is a cut in the epigraph Variable of the subproblem; its own
 * parameters (int_BDSlv_CutType, int_BDSlv_MaxRounds, int_BDSlv_CutNorm,
 * dblTRRadius and int_BDSlv_Pareto 2) are refused by the convex regime with
 * an exception rather than ignored, the corresponding choices being those
 * of the configuration of the master Solver:
 *
 * - convex regime: the master Objective is \f$ d( x ) + \sum_k v^k( x ) \f$,
 *   with the v^k() entering as C05Function; the master is handed to a
 *   CDASolver of the bundle family (e.g., BundleSolver), which drives the
 *   cutting-plane / stabilized cutting-plane loop pulling linearizations from
 *   the BendersBFunction. This is the setting of the COAP15 reference. With
 *   continuous x this is the convex problem; with integer x it is either its
 *   continuous relaxation or, with a BundleSolver that keeps them integer
 *   (intIntVars == 1, with a proximal or trust-region master that a
 *   :MILPSolver solves as a mixed-integer problem), the stabilized Benders'
 *   decomposition of the COAP15 reference over the integer x [see
 *   BundleSolver::compute_integer()];
 *
 * - MILP regime: the master is a MILP with one epigraph
 *   Variable per subproblem (multi-cut) or a single aggregated one
 *   (single-cut), and the Benders cuts are added as dynamic Constraint; the
 *   master is solved by a MILPSolver, with BendersDecompositionSolver
 *   driving the outer cut loop (solve master, evaluate each v^k at the
 *   incumbent x, add the violated cuts, re-solve) until no violated cut
 *   remains. This is the setting of the ManSci18 reference, whose
 *   stabilization is either the trust region below or, on integer x, the
 *   convex regime [see above]. Nothing in the loop asks the x to be
 *   integer: on continuous x, with a master that is an LP or a convex QP,
 *   it is the cutting-plane method of Kelley, stabilized by the trust
 *   region if dblTRRadius is positive.
 *   A cut is violated when its value at the incumbent is above the epigraph
 *   Variable by more than dblCutTol times max( 1 , | that value | ); it is
 *   the value of the function when the subproblem is solved exactly, while a
 *   Solver that is not, e.g., a Lagrangian dual, gives a
 *   value above the cut, and the loop stops with the master value as lower
 *   bound and the values at the incumbent as upper one, returning
 *   kLowPrecision if they are farther apart than dblRelAcc says. The loop
 *   also stops, with kOK, as soon as the master value (without the box of
 *   the trust region below) is within dblRelAcc times max( 1 , | value | )
 *   of the best upper bound found so far, whether or not some cut is still
 *   violated at the incumbent: a master whose optimal face is not a single
 *   point can give, round after round, incumbents where the model is not
 *   exact yet and whose value is the one of the solution; the x are then
 *   put back to those of the best upper bound, where the value functions
 *   are evaluated once more, and the solution is that one.
 *
 * With dblTRRadius > 0 the MILP regime is stabilized by a trust
 * region: the master has the box \f$ | x_i - c_i | \leq \delta \f$ around a
 * center \f$ c \f$, which starts where the x are when compute() is called,
 * where the value functions are evaluated before the first master (which
 * gives the first cuts and \f$ f( c ) \f$), and moves to the incumbent
 * \f$ \bar{x} \f$ of a serious step, i.e., when
 * \f$ f( \bar{x} ) \leq f( c ) - m ( f( c ) - \underline{v} ) \f$, with
 * \f$ f \f$ the objective of (B), \f$ \underline{v} \f$ the value of the
 * master and \f$ m = 0.1 \f$; \f$ \delta \f$ starts at
 * dblTRRadius and doubles at each serious step at which the box is
 * binding. When no cut is violated at an incumbent at which the box is not
 * binding, or which is not a serious step, the box is taken away, and the
 * loop goes on as without it: the value of a master with the box is not a
 * lower bound, and get_lb() is \f$ - \infty \f$ until the box is gone,
 * while the master value at the end is. This is meant for continuous x,
 * which the master moves far from the solution as long as few cuts bound
 * them (e.g., unbounded x in the first rounds), and on which the box keeps
 * the cuts where the solution is: with integer x it is a heuristic phase,
 * after which the loop is the ordinary one. A box that
 * leaves out every x of the master is taken away as well.
 *
 * In both regimes dblMaxTime limits a whole call to compute(): the master
 * is given what is left of it, or the dblMaxTime of its own ComputeConfig
 * if that is shorter, and so is each subproblem, by the bundle-type master
 * in the convex regime and by this Solver in the MILP one, where the loop
 * stops with kStopTime at the first round that finds the time over, or as
 * soon as a subproblem stops on it. The Solver of the upper bound recovery
 * is given what is left, too [see strRecoveryBSC].
 *
 * In both regimes the BendersBFunction objects are the same; only the master
 * assembly and the loop driver differ. The "inner" solver of the master is
 * created via the Solver factory and configured via Configuration, so that
 * "how the master is solved" is not hard-wired (see str_Mstr_BSCfg).
 *
 * Where the master is assembled differs, too, because the two regimes need
 * to add different things to (B), and adding something to a Block, which is
 * the jealous guardian of its own contents, means embedding it into a larger
 * one:
 *
 * - in the MILP regime what is added are the epigraph Variable and the cuts,
 *   which do not belong to (B) at all: the master is therefore a Block of
 *   this Solver's own, holding them, into which (B) is *grafted* as its only
 *   sub-Block. The master Solver sees the x, the X and the d( x ) through
 *   (B), and (B) is left exactly as it was, whence *any* Block can be the
 *   root here. (B) keeps being a sub-Block of its father, if it has one,
 *   and the master passes it the Modification of (B), not its own ones, so
 *   that the Solver above (B), e.g., those of a Benders decomposition of
 *   which (B) is a subproblem, are told of the changes of (B) as before;
 *
 * - in the convex regime what is added are the sub-Block carrying the value
 *   functions, and they have to be sub-Block of the Block that holds the x,
 *   for that is the structure a bundle-type Solver reads: the master is
 *   always the copy of the abstract representation of (B) [see
 *   AbstractBlock::mirror()], the sub-Block that vintMasterBlock keeps in
 *   the master being copied into its root, so that what the master Solver
 *   changes in it reaches no other Solver of (B); the value functions are
 *   written in the copies of the x, the solution and the dual values are
 *   written back into (B) [see get_var_solution() and
 *   get_dual_solution()], and the changes of (B) out of the subproblems
 *   made in between two calls to compute() are made to the copy as well,
 *   one that the copy cannot follow having the reformulation done again
 *   [see AbstractBlock::mirror_forward_Modification()]; the bundle-type
 *   Solver starts from the values the x have, which therefore have to
 *   satisfy the Constraint X of (B).
 *
 * In neither regime are the subproblems removed from (B): they live
 * inside the BendersBFunction, and are declared *excluded* to the master
 * Solver [see Solver::set_excluded_blocks()], which is what "the master does
 * not see them" means without (B) having to be mutilated to say it.
 *
 * Current limitations (each is meant to become a pluggable extension point):
 *
 * - the coupling of each subproblem to x must be *affine* (linear terms in x
 *   inside FRowConstraint), as required by the BendersBFunction mapping;
 *
 * - the subproblems must be *convex* (typically LP), so that the LP-dual
 *   based Benders cuts are valid, unless the x are binary: then a
 *   subproblem whose Solver gives no dual solution, e.g., a mixed-integer
 *   one solved by a :MILPSolver, gives the optimality cut of the integer
 *   L-shaped method of Laporte and Louveaux and, if infeasible, the no-good
 *   cut [see BendersBFunction::intNoGood], which need dblSubLB to be finite
 *   and, in the convex regime, a master Solver that keeps the x binary.
 *
 * Both kinds of cut are duals of the subproblem, but they ask different things
 * of the Solver that produces them. The optimality cut is a linearization of
 * the value function, and *any* optimal dual solution gives a valid one,
 * basic or not: an interior-point method, whose solution is "central" rather
 * than a vertex, is not only allowed but can be expected to give stronger
 * cuts. The feasibility cut, instead, *is* the unbounded dual direction, i.e.,
 * the Farkas certificate, which is a ray of the dual polyhedron and therefore
 * has nothing to do with the algorithm: a Solver worth its name produces one
 * from an interior point as well. What does destroy it is the presolve, which
 * detects the infeasibility on the reduced problem and returns no certificate
 * for the original one, whence the presolve of the subproblem Solver has to
 * be switched off if feasibility cuts are wanted at all. If the certificate is
 * missing, exception is thrown rather than silently converging to a wrong
 * optimum. Note that a subproblem that is always feasible, e.g. because the
 * constraints that the master can make unsatisfiable carry a slack with a
 * large cost, needs no feasibility cut in the first place, and is therefore
 * the robust choice whenever the model allows it, nothing being then asked of
 * the subproblem Solver beyond solving it. */

class BendersDecompositionSolver : public CDASolver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types
 *  @{ */

 // "import" basic types from Block
 using Index = Block::Index;
 using c_Index = Block::c_Index;
 using Subset = Block::Subset;
 using Range = Block::Range;

 /// regime used to solve the master problem (O')
 enum master_regime_type {
  eConvexMaster = 0 ,  ///< convex master, solved by a bundle-type CDASolver
  eMILPMaster   = 1    ///< MILP master, Benders cuts as dynamic Constraint
  };

 /// how the Benders cuts are aggregated in the master
 enum cut_aggregation_type {
  eMultiCut  = 0 ,  ///< one epigraph Variable / cut family per subproblem
  eSingleCut = 1    ///< one aggregated epigraph Variable for all subproblems
  };

 /// what an infeasible subproblem is cut away with
 /** A subproblem that has no solution at the current x says that that x is
  * not feasible for the original problem either, and the master has to be
  * told so with a cut that no optimality one can give, the value function
  * being infinite there. There are three ways out:
  *
  * - the subproblem is never infeasible, which is the case whenever the
  *   constraints the master can make unsatisfiable carry a slack with a large
  *   enough cost: nothing is asked of the subproblem Solver then, and this is
  *   the robust choice whenever the model allows it;
  *
  * - the Farkas certificate of the infeasibility, i.e., the unbounded ray of
  *   the dual, which is the classical feasibility cut and the tightest of the
  *   three, but has to be produced by the subproblem Solver;
  *
  * - a no-good cut on the binary complicating Variable that appear in the
  *   subproblem, which merely forbids the current assignment: it asks
  *   nothing of the subproblem Solver, but it is only available when those
  *   Variable are all binary, and it is much weaker, cutting away one point
  *   at a time; it is the weakest form of the combinatorial Benders cuts of
  *   Codato and Fischetti, which restrict it to a minimal infeasible
  *   subsystem;
  *
  * - the cut of a *phase one*, i.e., of the problem that minimizes the total
  *   violation of the coupling Constraint by giving each of them a slack of
  *   unit cost, or of the cost int_BDSlv_PhaseOneWeights says [see
  *   phase_one_weight_type]. That problem is feasible whatever x, its value
  *   is zero exactly where the subproblem has a solution, and it is a value
  *   function like any other: its linearization at the incumbent, asked to be
  *   nonpositive, is a feasibility cut. Which cut a given infeasibility
  *   yields is decided by the normalization the certificate is subject to,
  *   and here the multipliers are bounded by the costs, which is the
  *   normalization Fischetti, Salvagnin and Zanette recommend: the cut is
  *   therefore not an arbitrary ray but the one a bounded separation problem
  *   selects. The subproblem is *replicated*, so nothing of the user's is
  *   touched, and the replica is the copy of its abstract representation
  *   that the Block makes of itself [see AbstractBlock::mirror()] rather
  *   than something assembled here: whatever that copy cannot reproduce is
  *   left out and said, which makes the phase one a relaxation, and a
  *   relaxation still cuts no feasible x; when its cut does not cut the
  *   incumbent the Farkas certificate is asked for instead.
  *
  * In both regimes the cut is the vertical linearization that the
  * BendersBFunction gives: the Farkas certificate, or, with #ePhaseOne, the
  * cut of the phase one, the certificate being asked for only when the
  * phase one gives none [see BendersBFunction::set_phase_one()], or, with
  * #eCombinatorial, the no-good cut [see BendersBFunction::intNoGood]. The
  * no-good cut is valid only at the binary points, hence in the convex
  * regime the master Solver has to keep the x binary (e.g., a BundleSolver
  * with intIntVars == 1): one that evaluates the value function at a point
  * where they are not makes the BendersBFunction throw std::logic_error. */

 enum feasibility_cut_type {
  eAlwaysFeasible = 0 ,  ///< the subproblem cannot be infeasible
  eFarkas         = 1 ,  ///< the Farkas certificate of the infeasibility
  eCombinatorial  = 2 ,  ///< a no-good cut on the binary complicating Variable
  ePhaseOne       = 3    ///< the cut of the minimum-violation problem
  };

 /// which of the many cuts a degenerate subproblem offers is taken
 /** A subproblem is very often dual degenerate, and then its optimal duals
  * are a face rather than a point: every one of them gives a valid cut, but
  * some of those cuts dominate the others, and which one the Solver happens
  * to return is arbitrary. A cut that is *not* dominated by any other is
  * called Pareto-optimal.
  *
  * \f[
  *   v^k( x ) \geq \alpha + g^\top x \quad \mbox{dominates} \quad
  *   v^k( x ) \geq \alpha' + g'^\top x
  * \f]
  * when it is above it everywhere on the master feasible set, so which cut
  * is Pareto-optimal depends on that set and not on the incumbent alone.
  * Magnanti and Wong obtain one by maximizing the cut at a *core point*, a
  * point in the relative interior of the master feasible set, subject to the
  * duals staying optimal for the incumbent; Papadakos observed that the extra
  * constraint can be dropped, the cut generated by solving the subproblem at
  * the core point alone being Pareto-optimal already, which turns the second
  * problem into another ordinary evaluation of the value function.
 *
 * Sherali and Lunday obtain a nondominated cut from one problem only, the
 * separation at the incumbent moved by a small step towards the core point,
 * \f[
 *   \bar{x} = \hat{x} + \mu ( x^\circ - \hat{x} ) \;,
 * \f]
 * whose optimal face is a single vertex for a small enough \f$ \mu \f$
 * (dbl_BDSlv_ParetoMu) and is one of the optimal ones at \f$ \hat{x} \f$;
 * on the instances measured \f$ \mu = 0.1 \f$ halves the rounds of the
 * static cut where \f$ 10^{-4} \f$ changes nothing, hence the default;
 * it is written for the unified cut only [see unified_cut_type], whose
 * separation problem is where a degenerate optimal face was measured, and
 * the cut is added when it is violated at the incumbent.
 *
 * In the convex regime #ePapadakos gives the cut at the core point to the
 * master Solver as one more linearization of each value function [see
 * build_pareto()], which the configuration of the master Solver has to ask
 * for (e.g., two items per component and iteration of a BundleSolver);
 * #eSheraliLunday is of the MILP regime alone. */

 enum cut_strengthening_type {
  eNoPareto  = 0 ,     ///< the cut the incumbent gives, whichever it is
  ePapadakos = 1 ,     ///< one more cut per round, generated at the core point
  eSheraliLunday = 2   ///< the unified cut separated at a perturbed incumbent
  };

 /// how a feasibility cut is scaled before it enters the master
 /** A feasibility cut is the Farkas certificate of an infeasible subproblem,
  * i.e., a ray of its dual polyhedron: a ray is defined up to a positive
  * multiplier, so how large the coefficients of the cut come out is an
  * accident of how the Solver normalized the certificate. The half-space the
  * cut describes does not change with the scaling, but everything the master
  * measures on it does, from the violation that decides whether it is
  * separated to the numerics of the row itself, whence dividing it by a norm
  * of its coefficients puts all the feasibility cuts on the same footing.
  * Which cut a given infeasibility yields is in fact decided by the
  * normalization imposed on the certificate, as Fischetti, Salvagnin and
  * Zanette show by writing the separation as a problem of its own.
  * Optimality cuts are not scaled, and cannot be: the epigraph Variable in
  * them has coefficient one, which fixes their scale. */

 enum feasibility_cut_norm_type {
  eNoNorm  = 0 ,  ///< the cut as the certificate comes out of the Solver
  eOneNorm = 1 ,  ///< divided by the 1-norm of its coefficients
  eTwoNorm = 2 ,  ///< divided by the 2-norm of its coefficients
  eInfNorm = 3    ///< divided by the largest of its coefficients
  };

 /// the cost of the slacks of the phase one, i.e., its normalization
 /** The multipliers of the phase one are bounded by the costs of its slacks,
  * so those costs are the normalization that selects its cut. With unit
  * costs the selection depends on how the coupling rows are written:
  * multiplying a row by k > 0 multiplies its slack by k, and the same
  * problem needs the cost of that slack divided by k, which unit costs do
  * not do. Weighting the slacks of each row by the inverse of the 2-norm of
  * its coefficients, those of the complicating Variable included, does it,
  * and makes the cut of the phase one independent of how the rows are
  * scaled: it is the same as scaling every coupling row to unit norm and
  * then giving its slacks unit costs. A row with no coefficients keeps its
  * unit cost. The deepest cut [see unified_cut_type] has no slacks, hence
  * nothing here applies to it.
  *
  * Both of those bound each multiplier on its own, which is the normalization
  * \f$ \pi \leq w \f$: the separation problem then ranges over a box. The
  * literature writes it instead as the single equation
  * \f$ \tilde{\omega}^{\top} \pi + \tilde{\omega}_0 \pi_0 = 1 \f$, which is a
  * simplex and not a box, and eStaticBSWeights is that: one slack for all the
  * rows rather than one per row, entering each of them with the weight of
  * that row, so that the column of the slack is the equation and its cost is
  * the one of the separation problem. The weights are those of the static cut
  * of Brandenberg and Stursberg, \f$ ( \tilde{\omega} , \tilde{\omega}_0 ) =
  * ( G \mathbf{1} , 1 ) \f$, i.e., each coupling row is weighted by the sum
  * of the row that the affine mapping writes into its side and the epigraph
  * inequality by one, which is what makes the cut support the epigraph: the
  * cuts of the box normalization are not guaranteed to, and this is the
  * property the two of them do not share.
  *
  * What it costs is that a row whose weight is zero cannot be relaxed at all,
  * one slack being all there is: the separation problem is then empty rather
  * than answered, exactly as the deepest one is, and the subproblem is
  * reported as having no solution for any \f$ x \f$. A row that the mapping
  * does not reach weighs zero by construction, which is intended, since a
  * violation of it is not something \f$ x \f$ can mend; a row it does reach
  * can weigh zero by cancellation, which is not, and is the reason to look at
  * the weights of a model before choosing this normalization over the box. */

 enum phase_one_weight_type {
  eUnitWeights     = 0 ,  ///< every slack costs one
  eRowNormWeights  = 1 ,  ///< the slacks of a row cost 1 / the norm of it
  eStaticBSWeights = 2    ///< one slack for all, weighted by the row sums
  };

/*--------------------------------------------------------------------------*/
 /// whether one cut is separated for both feasibility and optimality
 /** The classical decomposition asks the subproblem two separate questions,
  * is it feasible at the incumbent (and, if not, which ray says so) and, if
  * it is, what does its value function look like there: the answers are two
  * families of cuts, generated by two different mechanisms and each blind to
  * what the other sees. Cornuejols and Lemarechal, and after them Fischetti,
  * Salvagnin and Zanette, Conforti and Wolsey, Brandenberg and Stursberg,
  * observe that the two conditions defining the epigraph of the value
  * function can be separated *together*, by one cut-generating problem over
  * the polyhedron
  * \f[
  *   \{ ( \pi , \pi_0 ) \geq 0 : \pi^{\top} R + \pi_0 c^{\top} \geq 0 \}
  * \f]
  * where R is the matrix of the subproblem and c the cost of its Objective:
  * the cut it yields, \f$ \pi^{\top} ( F x - u ) + \pi_0 ( c^{\top} y -
  * \eta ) \leq 0 \f$, is a feasibility cut when \f$ \pi_0 = 0 \f$ and an
  * optimality cut when \f$ \pi_0 > 0 \f$, and which of the two it is comes
  * out of the separation rather than being decided in advance. Such a cut is
  * called *unified*.
  *
  * The unified cut is separated here by the very problem the phase one
  * already is, with the epigraph inequality \f$ c^{\top} y \leq \eta \f$
  * added to the coupling Constraint that carry a slack: the multipliers of
  * the phase one are bounded by the costs of the slacks, so those costs are
  * the normalization of the cut-generating problem, and the cost of the
  * slack of the epigraph inequality [see dbl_BDSlv_EpiWeight] is the weight
  * \f$ \tilde{\omega}_0 \f$ of the literature. The value of that problem is
  * zero exactly at the points of the epigraph, its linearization in
  * \f$ ( x , \eta ) \f$, asked to be nonpositive, is the cut, and an
  * infeasible subproblem needs no certificate: it is one more point where
  * the value is positive. This requires the MILP regime, \f$ \eta \f$ being
  * a Variable of the master, and un-aggregated cuts, each cut carrying the
  * \f$ \eta \f$ of its own subproblem.
  *
  * Since the multipliers are bounded by the costs of the slacks, what decides
  * how the cut divides itself between the two roles is the *ratio* between
  * the cost of the slack of the epigraph inequality and those of the coupling
  * Constraint, and not either of them: the ordinary optimality cut is the
  * limiting case where \f$ \pi_0 = 1 \f$ and \f$ \pi \f$ is free, i.e., where
  * that ratio goes to zero, while a ratio of one on a model whose Objective
  * is in money and whose coupling Constraint are in physical units caps the
  * multipliers of the latter far below the duals of the subproblem, and
  * yields a cut that is valid but much weaker than the ordinary one. The
  * costs of the coupling slacks are what int_BDSlv_PhaseOneWeights says, that
  * of the epigraph one is dbl_BDSlv_EpiWeight, and a model in which the two
  * are not commensurate needs the latter to be set accordingly.
  *
  * The ratio cannot be pushed as far as one likes, though: the costs are
  * coefficients of the separation problem, so an extreme one makes it
  * ill-conditioned, and the multipliers that come out of it are then only
  * approximately feasible for its dual, which is to say that the cut they
  * give is only approximately valid. What that looks like is a master whose
  * value ends up *above* the optimum, the cuts having removed it. The
  * separation is also not the only thing the loop trusts: a round that
  * separates no cut is confirmed by evaluating the value functions
  * themselves, which is what leaves the solution of each subproblem where
  * map_back_solution() reads it from anyway, and the loop goes on if one of
  * them turns out to be above its epigraph Variable after all.
  *
  * A normalization that needs no weight at all is eDeepest, where what is
  * bounded is not each multiplier but the cut it yields: asking
  * \f$ \| ( \pi^{\top} F , \pi_0 ) \|_{\infty} \leq 1 \f$ and maximizing the
  * violation selects, among the half-spaces that support the epigraph, the
  * one whose \f$ \ell_1 \f$ distance from \f$ ( \bar{x} , \bar{\eta} ) \f$ is
  * largest, and that distance is the \f$ \ell_1 \f$ distance of the point
  * from the epigraph itself. A bound on the coefficients of the cut is a
  * bound on an image of the multipliers rather than on the multipliers, so it
  * cannot be written as costs of the slacks; what it is, in the problem the
  * slacks live in, is their replacement by a displacement of the master
  * point. The coupling Constraint and the epigraph inequality get, in place
  * of a slack, the columns through which \f$ ( x , \eta ) \f$ reaches their
  * sides, so that a solution of the separation problem moves the point rather
  * than violating the rows, and the Objective is the \f$ \ell_1 \f$ norm of
  * that displacement: its value is how far the point has to move to become a
  * point of the epigraph, its linearization is the cut, and the multipliers
  * are bounded by construction, so there is nothing to tune. What it costs is
  * that the separation problem can be empty, which happens when a violated
  * row is one that \f$ x \f$ does not reach: no displacement mends it, hence
  * no subproblem is feasible for any \f$ x \f$, and the subproblem is
  * reported as such rather than answered with a cut. */

 enum unified_cut_type {
  eNoUnified = 0 ,  ///< feasibility and optimality cuts, separately
  eUnified   = 1 ,  ///< one cut for both, out of the phase one
  eDeepest   = 2    ///< the same, normalized on the cut instead of the slacks
  };

/*--------------------------------------------------------------------------*/
 /// whether (B) is given back as it was after each compute()
 /** Projecting the y^k out is not something this Solver does to a copy: the
  * x are taken out of the Constraint of each subproblem, which is a change
  * to (B), and in the MILP regime (B) itself is grafted into the master.
  * While that lasts, (B) is not the problem it was, so any other Solver
  * attached to it is looking at something else, and a BlockSolverConfig that
  * registers this Solver beside others, which is what a cross-check is, gives
  * the others the wrong answer.
  *
  * With eRestoreBlock the reformulation is done at the beginning of each
  * compute() and undone at the end of it: the x go back into the Constraint
  * they were taken from, with the coefficient and the side they had, (B) goes
  * back to its father, and everything this Solver had assembled around it is
  * disposed of. What that costs is the reformulation itself, paid once per
  * compute() instead of once per Block, and the cuts, which are pieces of the
  * master and are therefore thrown away with it, so that nothing is warm
  * started; what it buys is that (B) is a problem of its own whenever this
  * Solver is not inside compute(), hence that other Solver can be attached to
  * it and cross-checked against this one. The solution is written into the
  * Variable of (B) at the end of compute(), before the master and the
  * subproblems go, so that has_var_solution() still answers for it.
  *
  * With eKeepReformulation a subproblem that changes in between two calls to
  * compute() (its Objective, its Constraint, its Variable) leaves behind
  * what was built on it: the cuts of the MILP regime, which are constants
  * of the master and no longer bound its value function, and the replica
  * the phase one is solved on [see feasibility_cut_type], which is the
  * subproblem as it was. compute() then does the reformulation again, as
  * eRestoreBlock does at each call, in the MILP regime and in the convex one
  * with a phase one; in the convex one without it the master Solver is told
  * of the change by the value function itself, and keeps what it has. A
  * change of (B) out of the subproblems reaches the master Solver as it
  * is. */

 enum block_handling_type {
  eKeepReformulation = 0 ,  ///< the reformulation stays until the Solver goes
  eRestoreBlock      = 1    ///< (B) is given back after each compute()
  };

/** @} ---------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING BendersDecompositionSolver ----*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing BendersDecompositionSolver
 *  @{ */

 /// constructor: does nothing besides initialising fields to defaults
 BendersDecompositionSolver( void );

/*--------------------------------------------------------------------------*/

 /// destructor: tears down the internal master Block and BendersBFunction
 ~BendersDecompositionSolver( void ) override;

/*--------------------------------------------------------------------------*/

 /// attach the Solver to the Block (B), triggering the reformulation
 /** Besides the standard Solver::set_Block() bookkeeping, this scans (B) as
  * described in the general notes, detects the complicating Variable x and
  * the coupling Constraint of each sub-Block, and builds the internal master
  * Block together with one BendersBFunction per sub-Block. */
 void set_Block( Block * block ) override;

/*--------------------------------------------------------------------------*/
 /// set the ostream for the log
 /** The log goes to this Solver and, through their BendersBFunction, to the
  * Solver of the sub-Blocks (those of the phase one and of the replica at
  * the core point included), also those that are registered after this call,
  * at the first compute() of each [see BendersBFunction::set_inner_log()];
  * the master Solver gets it at each compute(), before its ComputeConfig. */
 void set_log( std::ostream * log_stream = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE Block -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the Block
 *  @{ */

 /// solve the Benders decomposition of (B)
 /** Drives the master solver according to the selected regime, returning the
  * usual Solver status codes. In the MILP regime this runs the outer Benders
  * cut loop; in the convex regime it delegates to the bundle-type master
  * solver, which performs the cutting-plane loop internally.
  *
  * The mutex of the Solver is held for the whole call. (B) is lock()-ed,
  * unless the identity of the Solver owns it already [see
  * Block::is_owned_by()], while its changes are followed and a stale
  * reformulation is dismantled, and, with eRestoreBlock, while the
  * solution is written into it (the BendersBFunction having the identity
  * lent) and the reformulation is dismantled; it is not while the
  * reformulation is done, which registers to the subproblems their Solver,
  * possibly in other threads, nor while the master is solved, since the
  * Solver of the master and of the subproblems lock what they solve
  * themselves. kBlockLocked is returned if (B) cannot be locked. */
 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the solution
 *  @{ */

 OFValue get_lb( void ) override;

 OFValue get_ub( void ) override;

 bool has_var_solution( void ) override;

 /// write the optimal x (and the recovered y^k) back into (B)
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// whether the Solver of the master has a dual solution
 /** In the convex regime the dual solution is that of the bundle-type
  * Solver of the master. In the MILP regime it is that of the :MILPSolver
  * of the master when the master is continuous, i.e., the duals of its
  * rows, those of (B) comprised, at the last master: with all the cuts the
  * master is a lower approximation of the value of (B) that is exact at
  * its optimum, hence the duals of rows of (B) whose sides a Solver above
  * writes, as a BendersDecompositionSolver of which (B) is a subproblem
  * does, give a linearization of the value of (B) as a function of those
  * sides, as for a linear program; this is what a nested Benders
  * decomposition reads. Since the MILP master is the problem times the
  * weight of the Objective of (B), get_dual_solution() divides the duals of
  * the rows of (B) by it, so that they are in the scale of get_lb() and
  * get_ub(). The constant of the linearization that a Solver above computes
  * from the bound is get_lb(), hence there is no dual solution while it is
  * not finite: + INF for an infeasible (B), - INF for a bundle-type master
  * that knows no lower bound on the value functions [see dblSubLB]. */

 bool has_dual_solution( void ) override;

/*--------------------------------------------------------------------------*/
 /// the constraints weights are applied
 /** The coefficient of a complicating Variable in a Constraint of a
  * subproblem goes in the mapping of its BendersBFunction multiplied by its
  * weight [see x_weight()], the rest being up to the Solver of the master and
  * of the subproblems, which refuse a weight they do not apply. */

 [[nodiscard]] bool handles_constraints_weight( void ) const override {
  return( true );
  }

 void get_dual_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// the number of iterations of the cutting-plane loop
 /** The loop is run by the Solver of the master, be it the bundle of the
  * convex regime or this Solver itself in the MILP one: it is therefore the
  * count of the master Solver in the former case and the number of rounds of
  * the cutting-plane loop in the latter, and it is zero if nothing has been
  * solved yet. */

 long get_elapsed_iterations( void ) const override;

/*--------------------------------------------------------------------------*/
 /// the number of Benders cuts generated in the MILP regime
 /** The number of cuts the cutting-plane loop of the MILP regime has added to
  * the master so far, which is what tells a multi-cut run from a single-cut
  * one: they may well do the same number of iterations while adding a very
  * different number of cuts. In the convex regime the cuts are the
  * linearizations the master Solver asks for, and they are counted by it. */

 [[nodiscard]] long get_num_cuts( void ) const { return( f_cuts ); }

/*--------------------------------------------------------------------------*/
 /// the time since the last call to compute() began [see dblMaxTime]

 double get_elapsed_time( void ) const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS FOR HANDLING PARAMETERS ---------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling parameters
 *
 * The parameters of the master Solver are not parameters of
 * BendersDecompositionSolver: they are set by the BlockSolverConfig of the
 * master [see str_Mstr_BSCfg], and the get_num_*_par() count only the
 * BendersDecompositionSolver-specific ones.
 *  @{ */

 /// public enum of the int parameters of BendersDecompositionSolver
 enum int_par_type_BDSlv {
  int_BDSlv_iBCopy = intLastParCDAS ,
  ///< copy (R3_Block) vs evict the sub-Block into the BendersBFunction;
  ///< reserved: the sub-Block is always evicted, set_par() throws on any
  ///< value but 0, and (B) is kept intact between calls by
  ///< int_BDSlv_Restore instead

  int_BDSlv_Regime ,
  ///< master regime, a master_regime_type value

  int_BDSlv_CutType ,
  ///< cut aggregation, a cut_aggregation_type value; of the MILP regime,
  ///< the convex one refusing any value but the default

  int_BDSlv_FeasCut ,
  ///< how an infeasible subproblem is cut away, a feasibility_cut_type value

  int_BDSlv_MaxRounds ,
  ///< cap on the number of cut rounds in the MILP regime, the convex one
  ///< refusing a finite value (intMaxIter of the master Solver is the cap)

  int_BDSlv_Pareto ,
  ///< cut strengthening, a cut_strengthening_type value

  int_BDSlv_CutNorm ,
  ///< scaling of the feasibility cuts, a feasibility_cut_norm_type value;
  ///< of the MILP regime, the convex one refusing any value but the default

  int_BDSlv_PhaseOneWeights ,
  ///< costs of the slacks of the phase one, a phase_one_weight_type value

  int_BDSlv_Unified ,
  ///< one cut for feasibility and optimality, a unified_cut_type value

  int_BDSlv_Restore ,
  ///< whether (B) is given back after each compute(), a block_handling_type;
  ///< the reformulation is undone, nothing is copied [see int_BDSlv_iBCopy]

  intLastBDSlvPar  ///< first allowed parameter value for derived classes
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// public enum of the double parameters specific to this Solver
 enum dbl_par_type_BDSlv {
  dbl_BDSlv_CoreMove = dblLastParCDAS ,
  ///< how far the core point moves towards the incumbent, in [ 0 , 1 ]

  dbl_BDSlv_EpiWeight ,
  ///< cost of the slack of the epigraph inequality in the unified cut, the
  ///< deepest one having no slack to give a cost to

  dbl_BDSlv_ParetoMu ,
  ///< step towards the core point of the cut of Sherali and Lunday,
  ///< in ( 0 , 1 )

  dblTRRadius ,
  ///< initial radius of the trust region of the MILP regime, 0 for none;
  ///< the convex one refuses a positive value, its trust region being that
  ///< of the master Solver (intMPStbl 4 of BundleSolver)

  dblCutTol ,
  ///< how much a cut of the MILP regime has to be violated at the incumbent
  ///< to be added, relative to max( 1 , | value | ) of the cut there

  dblSubLB ,
  ///< global lower bound on the value function of each subproblem, given to
  ///< its BendersBFunction for the master Solver of the convex regime
  ///< [see BendersBFunction::set_global_lower_bound()], - Inf for none; the
  ///< cut of the integer L-shaped method of a subproblem whose Solver gives
  ///< no dual solution needs it finite [see BendersBFunction::intNoGood]

  dblLastBDSlvPar  ///< first allowed parameter value for derived classes
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// public enum of the vector-of-int parameters specific to this Solver
 /** Which sub-Block are the master and which Variable are the complicating
  * ones is not something that can be read off a Block: the same Block admits
  * many Benders reformulations, and which one is wanted is a choice of
  * whoever poses the problem. These two say it, in the simplest way that
  * covers the models whose subproblems are sub-Block of the master: the
  * *positions* of the sub-Block that belong to the master, the subproblems
  * being the ones that are left, and the positions of the complicating
  * Variable among those the master exposes.
  *
  * Both empty, which is the default, is the convention this Solver had
  * before they existed: the root is the master, every sub-Block of it is a
  * subproblem, and every ColVariable of the root is complicating. */

 enum vint_par_type_BDSlv {
  vintMasterBlock = vintLastParCDAS ,
  ///< positions of the sub-Block that are part of the master

  vintMasterVars ,
  ///< positions, among those of the master, of the complicating Variable

  vintLastBDSlvPar  ///< first allowed parameter value for derived classes
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// public enum of the string parameters specific to this Solver
 enum str_par_type_BDSlv {
  str_BDSlv_MSName = strLastParCDAS ,
  ///< unused: the master Solver is the first one of str_Mstr_BSCfg

  str_Bsub_BSCfg ,
  ///< filename of the default BlockSolverConfig for the subproblems

  str_Mstr_BSCfg ,
  ///< filename of the BlockSolverConfig for the master Block, mandatory: its
  ///< first Solver, a CDASolver, is the master Solver

  strRecoveryBSC ,
  ///< filename of the BlockSolverConfig of the recovery of a feasible
  ///< solution, empty (default) for none [see recover_upper_bound()]

  strPhaseOneBSC ,
  ///< filename of the BlockSolverConfig of the replicas of the phase one,
  ///< empty (default) for that of the subproblems [see str_Bsub_BSCfg]; a
  ///< replica whose Solver has the tolerance of that of its subproblem may
  ///< find no violation in a subproblem infeasible by about that tolerance

  strLastBDSlvPar  ///< first allowed parameter value for derived classes
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_int_par( void ) const override;

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override;

 [[nodiscard]] idx_type get_num_vint_par( void ) const override;

 [[nodiscard]] idx_type get_num_str_par( void ) const override;

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::vector< int > & get_dflt_vint_par( idx_type par )
  const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type vint_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & vint_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

 using CDASolver::set_par;  // restore the hidden overloaded methods
 using CDASolver::get_int_par;
 using CDASolver::get_dbl_par;
 using CDASolver::get_str_par;
 using CDASolver::get_vint_par;

 /// set an int parameter
 /** Besides its own ones, BendersDecompositionSolver listens to intMaxThread
  * of ThinComputeInterface: the number of threads evaluating the
  * subproblems of a round in the MILP regime, giving them their Solver, and
  * solving them at the design in the recovery of both regimes [see
  * strRecoveryBSC], 1 (default) doing it one after the other and 0 with one
  * thread per core [see ThinComputeInterface::max_thread()]. The threads
  * come from the Executor of the Solver [see Solver::executor()]: below the
  * Executor of a caller, intMaxThread bounds the share taken from it, and 0
  * takes it whole; the Solver of the subproblems that run in parallel find
  * as their own the Executor of the call, and take their share of it. */

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 void set_par( idx_type par , const std::string & value ) override;

 void set_par( idx_type par , std::vector< int > && value ) override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par ) const override;

 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*----------------------- PROTECTED METHODS --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// scan (B), build the master Block and the per-subproblem BendersBFunction
 /** (B) is lock()-ed by the identity of this Solver, unless it owns it
  * already, while its abstract representation is generated, it is copied
  * (convex regime) and each subproblem is made the inner Block of its
  * BendersBFunction, i.e., while the father of the subproblems and their
  * rows change, so that whoever reads the Block tree under a lock never
  * finds a half-changed father; it is given back before the Solver of the
  * subproblems, which lock them in turn, are attached. Returns false, having
  * done nothing, if (B) cannot be locked. An exception leaves (B) as it was
  * before, whatever had been done being dismantled [see dismantle()]. */

 bool reformulate( void );

 /// the body of reformulate(), with (B) locked by \p lck

 void guts_of_reformulate( BlockLock & lck );

 /// sort v_x and v_mx as the LinearFunction of the Objective of f_mirror
 /// lists the x, those it does not have last [see BundleSolver::set_Block()]
 void sort_x_as_objective( void );

 /// brings into the copy that is the convex master the changes of (B) out
 /// of the subproblems since the last compute(), which the Modification in
 /// v_mod tell, and empties v_mod
 void follow_Block( void );

 /// whether \p mod tells of a change of (B) out of the subproblems
 bool of_master( const Modification * mod ) const;

 /// detect, in sub-Block sbi, the Constraint that are linear in x and turn
 /// them into the affine mapping (A_k, b_k) of the k-th BendersBFunction
 void build_BendersBFunction( Index k );

/*--------------------------------------------------------------------------*/
 /// builds the replica of subproblem k that gives the Pareto-optimal cuts
 /** In the convex regime with #ePapadakos the cut at the core point comes
  *  from a replica of subproblem k, i.e., a copy of it [see
  *  AbstractBlock::mirror()] taken once its x terms have left it, with the
  *  same mapping \p A, \p b, \p sides on the copies of \p cns, whose
  *  active Variable are this Solver's own and hold the core point; the value
  *  function of subproblem k gives it to the master Solver [see
  *  BendersBFunction::set_pareto()], which therefore needs to ask for more
  *  than one linearization per component and iteration. */

 void build_pareto( Index k , const BendersBFunction::MultiVector & A ,
                    const BendersBFunction::RealVector & b ,
                    const BendersBFunction::ConstraintVector & cns ,
                    const BendersBFunction::ConstraintSideVector & sides );

/*--------------------------------------------------------------------------*/
 /// build the phase-one value function of subproblem \p k
 /** Takes the abstract copy of subproblem \p k [see AbstractBlock::mirror()],
  *  gives each of its coupling Constraint, the copies of the ones at the
  *  positions \p cpl in the order the Constraint of the subproblem are
  *  scanned, a slack per side, and makes the sum of those slacks, each at
  *  the cost int_BDSlv_PhaseOneWeights says [see phase_one_weight_type],
  *  the Objective: the value of the problem is then the least weighted
  *  violation of the coupling, which is zero exactly where the subproblem
  *  has a solution. The affine mapping is the one of the subproblem, \p A
  *  and \p b, on the same \p sides.
  *
  *  What the copy could not reproduce [see AbstractBlock::get_mirror_issues()]
  *  is left out, and written to the log if there is one: it turns the copy
  *  into a relaxation and the cut into a weaker, but still valid, one [see
  *  feasibility_cut_type]. The copy is taken once, when the reformulation is
  *  done, and it is not kept in synch with the subproblem afterwards. */

 void build_phase_one( Index k , const Subset & cpl ,
                       const std::vector< std::vector< double > > & A ,
                       const std::vector< double > & b ,
                       const std::vector< int > & sides );

 /// assemble the convex master Objective \f$ d( x ) + \sum_k v^k( x ) \f$
 void build_convex_master( void );

 /// assemble the MILP master with epigraph Variable and the cut family
 void build_MILP_master( void );

 /// run the outer Benders cut loop driving the MILP master
 int solve_MILP_master( void );

 /// give (B) back what belongs to it and release what this Solver owns
 /** Undoes what reformulate() has assembled: the master Solver is released,
  * each subproblem is given back to (B), which is its owner, and the master
  * Block is dismantled, i.e., deleted if this Solver has built it and
  * stripped of the value-function sub-Block if it is (B) itself.
  *
  * What is *not* undone is the reformulation of the subproblems: the x terms
  * that have been stripped out of their Constraint stay inside the
  * BendersBFunction, i.e., (B) is consumed by this Solver as far as the
  * coupling Constraint are concerned. */

 void dismantle( void );

 /// translate the master x and the subproblem y^k back into (B)
 void map_back_solution( void );

 /// recovers a feasible solution at the design of the master
 /** Called at the end of compute() when strRecoveryBSC is not empty, in
  * both regimes. The value of a subproblem solved by a Solver that is not
  * exact, e.g., a Lagrangian dual over the units of a unit commitment, is a
  * bound, hence so is the upper bound that the cutting-plane loop, or the
  * bundle of the convex regime, records. Here each subproblem is solved once
  * more at the design of the master (in the convex regime, the best point
  * of the bundle) by the Solver that the BlockSolverConfig in strRecoveryBSC
  * attaches to it (e.g., a :MILPSolver), in additive mode, and detached
  * afterwards, the subproblems in intMaxThread threads; the upper bound
  * becomes the cost of the design plus the sum of those values, i.e., the
  * value of a feasible solution. A Solver stopped by its own limits (e.g.,
  * the dblMaxTime of the ComputeConfig in strRecoveryBSC) with a feasible
  * solution gives its value, which still bounds the subproblem. Returns kOK
  * if the upper bound is within dblRelAcc of the lower bound, kLowPrecision
  * if it is not, and the status of a subproblem whose Solver fails without
  * a feasible solution, leaving the upper bound as it was. */

 int recover_upper_bound( void );

/*--------------------------------------------------------------------------*/
 /// create the master Solver out of str_Mstr_BSCfg and register it
 /** Creates the Solver named by the BlockSolverConfig in str_Mstr_BSCfg,
  * gives it the corresponding ComputeConfig, tells it which sub-Block it has
  * to ignore and registers it to the master Block. The Solver is registered
  * *additively*, i.e., by hand rather than by applying the
  * BlockSolverConfig: applying it would replace the Solver registered to
  * (B), which is this BendersDecompositionSolver, and destroy it in the
  * middle of its own compute(). */

 void acquire_master_solver( void );

/*--------------------------------------------------------------------------*/
 /// give the master what is left of dblMaxTime

 void master_time_limit( void );

 /// give a subproblem what is left of dblMaxTime
 /** Gives the Solver of \p bf the shorter of what is left of dblMaxTime and
  * of \p own, the dblMaxTime that Solver has of its own. \p own is read the
  * first time it is needed, i.e., before any change, and a negative value
  * says it is not read yet; when this Solver has no time limit and \p own
  * has never been read, nothing is touched. */

 void sub_time_limit( BendersBFunction * bf , double & own );

 /// apply to \p block the BlockSolverConfig, or meta-configuration, in \p fn
 /** Applies to \p block the Configuration in the file \p fn, which is either
  * a BlockSolverConfig, applied as it is, or a "meta-configuration", i.e., a
  * SimpleConfiguration< std::map< std::string , Configuration * > > mapping
  * the classname() of a Block to the BlockSolverConfig for it, which is
  * dispatched by classname() over the whole sub-tree. The latter is what
  * makes heterogeneous subproblems configurable. The Solver it attaches are
  * added, with their Block, to \p attached, which the caller records in
  * v_sub_solvers, so that dismantle() detaches and deletes them; it only
  * touches \p block and \p attached, so that it can be called in many
  * threads on different Block. */

 void apply_BSCfg( Block * block , const std::string & fn ,
		   std::vector< std::pair< Block * , Solver * > > & attached );

 /// the constraints weight of the i-th x in the subproblems
 /** The product of the constraints weights [see
  * Block::set_constraints_weight()] from the Block of the i-th complicating
  * Variable up to (B), the latter excluded, which is the factor by which the
  * coefficient of that Variable in a Constraint of a subproblem is
  * multiplied in the mapping of its BendersBFunction: the subproblems are
  * sub-Block of (B) that do not contain the Variable, hence (B) is the
  * closest Block that contains both, and the weight is the same for all the
  * Constraint of all the subproblems (which are not in the tree of (B) any
  * longer when the mapping is built and undone). */

 [[nodiscard]] double x_weight( Index i ) const;

 /// translate a master-Solver int parameter index into the BDSlv index space
 [[nodiscard]] idx_type int_par_ms( idx_type par ) const;

 /// translate a master-Solver str parameter index into the BDSlv index space
 [[nodiscard]] idx_type str_par_ms( idx_type par ) const;

/*--------------------------------------------------------------------------*/
/*----------------------- PROTECTED FIELDS ---------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the master Block representing (O'): (B) itself, or a Block of this own
 AbstractBlock * f_master{};

 /// the copy of (B) that is the convex master when (B) is no AbstractBlock
 /** The convex master adds sub-Block to the Block that holds the x, which
  * only an AbstractBlock allows: when (B) is not one, the master is the copy
  * of its abstract representation [see AbstractBlock::mirror()], the value
  * functions are written in the copies of the x, and the solution of the
  * master is written back into the x of (B) [see get_var_solution()]. */

 AbstractBlock * f_mirror{};

 /// the sub-Block of (B) the master Solver has to ignore
 /** The subproblems now live inside the BendersBFunction, but they are still
  * sub-Block of (B): rather than being removed from it, which only an
  * AbstractBlock would allow and which would mutilate (B), they are declared
  * excluded to the master Solver [see Solver::set_excluded_blocks()]. */

 std::unordered_set< Block * > f_ignored;

 /// the father (B) had before being grafted into the master, if it was
 /** The master passes it the Modification of (B) while (B) is grafted, and
  * (B) goes back to it, under the lock of (B), when the master goes. */
 Block * f_Block_father{};

 /// the master Solver, created via factory and attached to f_master
 CDASolver * f_master_solver{};

 /// one BendersBFunction v^k( x ) per sub-Block of (B)
 std::vector< BendersBFunction * > v_BF;

 /// what tells this Solver that a subproblem has changed
 /** Stands between a BendersBFunction and its Observer, if it has one, to
  * which it passes on whatever it is given, and records that the value
  * function has changed when this happens out of compute() [see
  * block_handling_type]. */

 class SubproblemWatch : public Observer
 {
  public:
  SubproblemWatch( BendersDecompositionSolver * solver , Observer * next )
      : f_solver( solver ) , f_next( next ) { }

  [[nodiscard]] Block * get_Block( void ) const override {
   return( f_next ? f_next->get_Block() : nullptr );
   }

  // a change is to be known of even when nobody else wants to
  [[nodiscard]] bool anyone_there( void ) const override { return( true ); }

  void add_Modification( sp_Mod mod , ChnlName chnl = 0 ) override {
   if( ! f_solver->f_computing )
    f_solver->f_sub_changed = true;
   if( f_next && f_next->anyone_there() )
    f_next->add_Modification( mod , chnl );
   }

  ChnlName open_channel( ChnlName chnl = 0 ,
			 GroupModification * gmpmod = nullptr ) override {
   if( f_next )
    return( f_next->open_channel( chnl , gmpmod ) );
   delete gmpmod;
   return( 0 );
   }

  void close_channel( ChnlName chnl , bool force = false ) override {
   if( f_next )
    f_next->close_channel( chnl , force );
   }

  void set_default_channel( ChnlName chnl = 0 ) override {
   if( f_next )
    f_next->set_default_channel( chnl );
   }

  private:
  BendersDecompositionSolver * f_solver;
  Observer * f_next;
  };

 /// the SubproblemWatch of each BendersBFunction in v_BF
 std::vector< std::unique_ptr< SubproblemWatch > > v_watch;

 /// true if a subproblem has changed since the reformulation was done
 bool f_sub_changed = false;

 /// true if the convex master no longer is a copy of (B), i.e., (B) has
 /// changed in a way its copy cannot follow [see follow_Block()]
 bool f_mirror_stale = false;

 /// true while compute() runs, whose own changes are not a change
 bool f_computing = false;

 /// the sub-Block carrying the value functions in the convex master
 std::vector< AbstractBlock * > v_wrap;

 /// the complicating (first-stage) Variable x, in master order
 std::vector< ColVariable * > v_x;

 /// the x as the master has them: v_x, or their copies in f_mirror
 std::vector< ColVariable * > v_mx;

 /// the position of each complicating Variable in v_x
 std::map< const ColVariable * , Index > x_index;

 /// which sub-Block of (B) are the subproblems, in the order they are dealt
 /// with: everything that vintMasterBlock does not keep in the master

 std::vector< Index > v_sub;

 /// the epigraph Variable of the MILP master, one per cut family
 /** Deleted by this Solver after the value functions of the phase one,
  * which are on them, and not by the master. */

 std::vector< ColVariable > * v_eta{};

 /// the Benders cuts of the MILP master
 std::list< FRowConstraint > * v_cuts{};

 /// the rows of the trust region of the MILP master, one per x
 std::list< FRowConstraint > * v_trust{};

 /// the phase-one value function of each subproblem, if it is being used
 /** One per subproblem, each on a replica of it that carries a slack of unit
  * cost on every coupling Constraint [see feasibility_cut_type]; empty unless
  * int_BDSlv_FeasCut says #ePhaseOne. */

 std::vector< BendersBFunction * > v_BF1;

 /// the replicas the phase-one value functions are built on
 std::vector< Block * > v_phase1;

 /// the Objective made for a replica of the phase one that had none
 /** A replica does not delete an Objective given to it [see
  * Block::set_objective()]: these are deleted after the replicas [see
  * build_phase_one()]. */

 std::vector< std::unique_ptr< Objective > > v_phase1_obj;

 /// the value functions at the core point, in the convex regime
 /** One per subproblem, empty unless int_BDSlv_Pareto says #ePapadakos and
  * the regime is the convex one [see build_pareto()]. */

 std::vector< BendersBFunction * > v_BFP;

 /// the Variable holding the core point of each of #v_BFP
 std::vector< std::unique_ptr< std::vector< ColVariable > > > v_core_x;

 /// true once the reformulation has been done
 bool f_reformulated = false;

 /// the value of the master at the last compute()
 OFValue f_value = 0;

 /// the upper bound of the master at the last compute()
 OFValue f_ub = Inf< OFValue >();

 /// true if a solution of the master is available
 bool f_solved = false;

 /// the sides each coupling Constraint had before the x were taken out of it
 std::vector< std::vector< std::pair< double , double > > > v_sides0;

 /// the x terms each coupling Constraint had, with their coefficients,
 /// which are put back as they were [see dismantle()]: the opposite of the
 /// mapping divided by the weight of the x would be lost with a weight 0
 std::vector< std::vector< LinearFunction::v_coeff_pair > > v_coeff0;

 /// the coupling Constraint of each subproblem, those of its
 /// BendersBFunction, which dismantle() reads where the BendersBFunction is
 /// not there, as when an exception has come before it was made
 std::vector< BendersBFunction::ConstraintVector > v_cns0;

 /// the core point the Pareto-optimal cuts are generated at, in master order
 std::vector< double > v_core;

 /// the epigraph part of that core point, one per subproblem, which a
 /// unified cut needs and an ordinary one does not
 std::vector< double > v_core_eta;

 /// the solution of the MILP regime when its loop has stopped at the
 /// incumbent of the best upper bound rather than at the last one of the
 /// master: the Variable of (B) the master holds, the x and the epigraph
 /// Variable with their values, written back by get_var_solution() in place
 /// of the solution of the master Solver; empty otherwise
 std::vector< std::pair< ColVariable * , double > > v_best_sol;

 /// the number of cuts added to the MILP master
 long f_cuts = 0;

 /// the number of rounds of the cutting-plane loop of the MILP regime
 long f_rounds = 0;

 // ----- parameters -------------------------------------------------------

 /// the Solver attached to the subproblems by apply_BSCfg(), with the Block
 /// each of them is attached to, which dismantle() detaches and deletes
 std::vector< std::pair< Block * , Solver * > > v_sub_solvers;

 int f_iBCopy = 0;       ///< int_BDSlv_iBCopy

 int f_regime = eConvexMaster;  ///< int_BDSlv_Regime

 int f_cut_type = eMultiCut;    ///< int_BDSlv_CutType

 int f_feas_cut = eFarkas;  ///< int_BDSlv_FeasCut

 int f_max_rounds = Inf< int >();  ///< int_BDSlv_MaxRounds

 int f_pareto = eNoPareto;  ///< int_BDSlv_Pareto

 double f_core_move = 0.5;  ///< dbl_BDSlv_CoreMove

 double f_pareto_mu = 0.1;  ///< dbl_BDSlv_ParetoMu

 double f_tr_radius = 0;  ///< dblTRRadius
 double f_cut_tol = 1e-9;   ///< dblCutTol
 double f_rel_acc = 1e-6;   ///< dblRelAcc, the gap kOK tolerates

 double f_max_time = Inf< double >();  ///< dblMaxTime, for a whole call

 double f_master_max_time = Inf< double >();
                           ///< the dblMaxTime the master is configured with

 /// the dblMaxTime the Solver of each v_BF and v_BF1 is configured with
 /// [see sub_time_limit()]
 std::vector< double > v_BF_max_time;
 std::vector< double > v_BF1_max_time;

 std::chrono::steady_clock::time_point f_start;  ///< when compute() began

 int f_cut_norm = eNoNorm;  ///< int_BDSlv_CutNorm

 int f_p1_weights = eUnitWeights;  ///< int_BDSlv_PhaseOneWeights

 int f_unified = eNoUnified;  ///< int_BDSlv_Unified

 int f_restore = eKeepReformulation;  ///< int_BDSlv_Restore

 int f_max_thread = 1;  ///< intMaxThread

 double f_epi_weight = 1;  ///< dbl_BDSlv_EpiWeight
 double f_sub_lb = - Inf< double >();  ///< dblSubLB

 std::string f_MSName;   ///< str_BDSlv_MSName

 std::string f_Bsub_BSCfg;  ///< str_Bsub_BSCfg

 std::string f_Mstr_BSCfg;  ///< str_Mstr_BSCfg
 std::string f_RecoveryBSC;  ///< strRecoveryBSC
 std::string f_PhaseOneBSC;  ///< strPhaseOneBSC

 /// whether f_ub is the value of a solution recovered in the last compute()
 bool f_recovered = false;

 std::vector< int > v_master_block;  ///< vintMasterBlock

 std::vector< int > v_master_vars;   ///< vintMasterVars

/*--------------------------------------------------------------------------*/
/*------------------------- PRIVATE PART OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class BendersDecompositionSolver )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* BendersDecompositionSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------- End File BendersDecompositionSolver.h ----------------------*/
/*--------------------------------------------------------------------------*/
