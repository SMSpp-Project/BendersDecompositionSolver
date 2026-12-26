/*--------------------------------------------------------------------------*/
/*------------------ File BendersDecompositionSolver.cpp -------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the BendersDecompositionSolver class.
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
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BendersDecompositionSolver.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "DQuadFunction.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "SMSTypedefs.h"

#include <algorithm>

#include <atomic>

#include <cmath>

#include <exception>

#include <functional>

#include <iomanip>

#include <mutex>

#include <system_error>

#include <thread>

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register BendersDecompositionSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( BendersDecompositionSolver );

/*--------------------------------------------------------------------------*/

// names of the BendersDecompositionSolver-specific parameters

static const std::vector< std::string > int_pars_BDSlv = {
 "int_BDSlv_iBCopy" ,
 "int_BDSlv_Regime" ,
 "int_BDSlv_CutType" ,
 "int_BDSlv_FeasCut" ,
 "int_BDSlv_MaxRounds" ,
 "int_BDSlv_Pareto" ,
 "int_BDSlv_CutNorm" ,
 "int_BDSlv_PhaseOneWeights" ,
 "int_BDSlv_Unified" ,
 "int_BDSlv_Restore"
 };

static const std::vector< std::string > dbl_pars_BDSlv = {
 "dbl_BDSlv_CoreMove" ,
 "dbl_BDSlv_EpiWeight" ,
 "dbl_BDSlv_ParetoMu" ,
 "dblTRRadius" ,
 "dblCutTol" ,
 "dblSubLB"
 };

static const std::vector< std::string > vint_pars_BDSlv = {
 "vintMasterBlock" ,
 "vintMasterVars"
 };

static const std::vector< std::string > str_pars_BDSlv = {
 "str_BDSlv_MSName" ,
 "str_Bsub_BSCfg" ,
 "str_Mstr_BSCfg" ,
 "strRecoveryBSC" ,
 "strPhaseOneBSC"
 };

/*--------------------------------------------------------------------------*/
/*-------------------------- THE MASTER OF (B) -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/* The master of the MILP regime: an AbstractBlock into which (B) is grafted
 * as its only sub-Block [see build_MILP_master()], while the father of (B)
 * keeps it among its sub-Block. The Modification of (B) come here, being the
 * father of (B) now, and are passed to the father (B) had as well, so that
 * whoever listens to that one hears them as before the graft; those of the
 * master itself (the epigraph Variable, the cuts and the rows of the trust
 * region) are of this Solver alone and are not. No weight is involved: the
 * Modification is the same object, (B) is not changed, and the master is
 * not an ancestor of that father, hence a Solver gets the Modification once,
 * from the only one of the two chains it is on. A channel is a name of one
 * chain, and on the other one the Modification goes on the default channel.
 */

class MILPMaster : public AbstractBlock
{
 public:

 MILPMaster( Block * graft , Block * father )
  : AbstractBlock() , f_graft( graft ) , f_father( father ) {}

 void add_Modification( sp_Mod mod , ChnlName chnl = 0 ) override {
  const bool mine = chnl && std::any_of( v_GroupMod.begin() ,
                                         v_GroupMod.end() ,
                                         [ chnl ]( const auto & gm ) {
                                          return( gm.first == chnl ); } );
  if( f_father )
   forward( mod , mine ? 0 : chnl );
  AbstractBlock::add_Modification( std::move( mod ) ,
                                   ( chnl && ( ! mine ) ) ? 0 : chnl );
  }

 // what is read by anyone listening to (B) is read on both chains
 [[nodiscard]] Modification::ModConcern concerned( void ) const override {
  auto c = AbstractBlock::concerned();
  if( f_father ) {
   c |= f_father->concerned();
   if( c & Modification::eModPhys )
    c |= Modification::eModAbst;
   }
  return( c );
  }

 [[nodiscard]] bool variable_ops_taken_whole( void ) const override {
  return( AbstractBlock::variable_ops_taken_whole() &&
          ( ( ! f_father ) || f_father->variable_ops_taken_whole() ) );
  }

 private:

 // 1 if all the atomic Modification in mod are of (B) or below it, 0 if
 // none is (or there is none), -1 if some are and some are not
 int of_graft( const Modification * mod ) const {
  if( auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
   int r = 2;  // nothing seen yet
   for( const auto & sm : gm->sub_Modifications() ) {
    const int o = of_graft( sm.get() );
    if( o == 2 )
     continue;
    if( ( o < 0 ) || ( ( r != 2 ) && ( r != o ) ) )
     return( -1 );
    r = o;
    }
   return( r );
   }

  for( const Block * b = mod->get_Block() ; b && ( b != this ) ;
       b = b->get_f_Block() )
   if( b == f_graft )
    return( 1 );
  return( 0 );
  }

 // passes to the father of (B) what of mod is of (B): a group of (B) alone
 // whole, a mixed one by its pieces
 void forward( const sp_Mod & mod , ChnlName chnl ) {
  const int o = of_graft( mod.get() );
  if( o == 1 )
   f_father->add_Modification( mod , chnl );
  else
   if( o < 0 ) {
    const auto & gm = static_cast< const GroupModification & >( *mod );
    for( const auto & sm : gm.sub_Modifications() )
     forward( sm , chnl );
    }
  }

 Block * f_graft;   ///< (B)
 Block * f_father;  ///< the father (B) had before the graft, if any
 };

}  // end( unnamed namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

// calls one( k ) for each k in [ 0 , K ), in at most nt threads (this one
// among them), each k taken by the first thread that is free; the first
// exception thrown stops the others at their next k and is thrown again here;
// the threads that cannot be created (std::system_error) are left out, and
// those that have been, this one included, do all the k

static void parallel_for( std::size_t K , int nt ,
			  const std::function< void( std::size_t ) > & one )
{
 nt = int( std::min( std::size_t( std::max( nt , 1 ) ) , K ) );
 if( nt <= 1 ) {
  for( std::size_t k = 0 ; k < K ; ++k )
   one( k );
  return;
  }

 std::atomic< std::size_t > next( 0 );
 std::exception_ptr error;
 std::mutex error_mutex;

 auto worker = [ & ]( void ) {
  for( ; ; ) {
   const std::size_t k = next++;
   if( k >= K )
    return;
   try {
    one( k );
    }
   catch( ... ) {
    std::lock_guard< std::mutex > guard( error_mutex );
    if( ! error )
     error = std::current_exception();
    next = K;  // the others stop at their next k
    return;
    }
   }
  };

 std::vector< std::thread > pool;
 pool.reserve( nt - 1 );
 try {
  for( int t = 1 ; t < nt ; ++t )
   pool.emplace_back( worker );
  }
 catch( const std::system_error & ) {}  // fewer threads, the same work
 worker();
 for( auto & th : pool )
  th.join();

 if( error )
  std::rethrow_exception( error );
 }

/*--------------------------------------------------------------------------*/
/*--------------- CONSTRUCTING AND DESTRUCTING -----------------------------*/
/*--------------------------------------------------------------------------*/

BendersDecompositionSolver::BendersDecompositionSolver( void )
 : CDASolver() {}

/*--------------------------------------------------------------------------*/

BendersDecompositionSolver::~BendersDecompositionSolver( void )
{
 dismantle();

 }  // end( BendersDecompositionSolver::~BendersDecompositionSolver )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::set_log( std::ostream * log_stream )
{
 CDASolver::set_log( log_stream );
 for( auto bfs : { & v_BF , & v_BF1 , & v_BFP } )
  for( auto bf : *bfs )
   if( bf )
    bf->set_inner_log( f_log );
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::set_Block( Block * block )
{
 if( block == f_Block )  // nothing to do
  return;

 dismantle();   // whatever was assembled around the previous (B) goes

 CDASolver::set_Block( block );

 /* Reformulating here is reformulating once and for all, which is what is
  * wanted unless (B) has to be a problem of its own in between two calls to
  * compute() [see block_handling_type]. */

 if( ! ( block && ( f_restore == eKeepReformulation ) ) )
  return;

 // either way nothing is left done, and the Solver is left without a Block
 bool done;
 try {
  done = reformulate();
  }
 catch( ... ) {
  CDASolver::set_Block( nullptr );
  throw;
  }

 if( ! done ) {
  CDASolver::set_Block( nullptr );
  throw( std::runtime_error( "BendersDecompositionSolver::set_Block: "
                             "unable to lock the Block" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::dismantle( void )
{
 if( ! f_reformulated )   // there is nothing to dismantle
  return;

 if( f_master_solver ) {
  if( f_master )
   f_master->unregister_Solver( f_master_solver );
  delete f_master_solver;
  f_master_solver = nullptr;
  }

 /* The Solver of the subproblems (and of the replicas of their phase one)
  * are this Solver's, attached by str_Bsub_BSCfg: they are detached and
  * deleted first, while the subproblems are still where they were attached,
  * so that what they did to them is undone before anything else is, e.g., a
  * LagrangianDualSolver putting back under their fathers the sub-Block it
  * took into its LagBFunctions. */

 for( auto & [ blk , slv ] : v_sub_solvers ) {
  blk->unregister_Solver( slv );
  delete slv;
  }
 v_sub_solvers.clear();

 /* Projecting the y^k out has taken the x out of the Constraint of the
  * subproblem, and that is a change to (B), not to anything of this Solver's
  * own: they are put back here, with the coefficient they had, which the
  * mapping carries the opposite of, and with the sides they had, which the
  * mapping has been overwriting at every evaluation. (B) is thus the problem
  * it was before this Solver saw it, which is what lets anybody else look at
  * it [see block_handling_type]. */

 for( Index k = 0 ; k < v_BF.size() ; ++k ) {
  auto bf = v_BF[ k ];
  if( k >= v_sides0.size() )
   continue;

  // without its BendersBFunction, as when an exception has come in between
  // [see reformulate()], the Constraint are those the x were taken out of
  if( ( ! bf ) && ( k >= v_cns0.size() ) )
   continue;
  const auto & cns = bf ? bf->get_constraints() : v_cns0[ k ];
  const auto & sd0 = v_sides0[ k ];
  const auto & cf0 = v_coeff0[ k ];

  for( Index j = 0 ; ( j < cns.size() ) && ( j < sd0.size() ) &&
                     ( j < cf0.size() ) ; ++j ) {
   auto cn = dynamic_cast< FRowConstraint * >( cns[ j ] );
   if( ! cn )
    continue;

   if( auto lf = dynamic_cast< LinearFunction * >( cn->get_function() ) ) {
    LinearFunction::v_coeff_pair cp( cf0[ j ] );

    if( ! cp.empty() ) {
     lf->add_variables( LinearFunction::v_coeff_pair( cp ) , eNoMod );

     for( auto & pr : cp )
      pr.first->add_active( cn );
     }
    }

   cn->set_lhs( sd0[ j ].first , eNoMod );
   cn->set_rhs( sd0[ j ].second , eNoMod );
   }
  }

 v_sides0.clear();
 v_coeff0.clear();
 v_cns0.clear();

 /* Each subproblem is owned by (B), which still has it among its sub-Block:
  * the BendersBFunction has to let go of it, or it would be deleted twice.
  * Giving it back means restoring its father, too, a BendersBFunction being
  * a Block itself and having made itself the father when it took it in. */

 for( auto bf : v_BF )
  if( auto sub = bf ? bf->get_inner_block() : nullptr ) {
   BlockLock lck( sub , f_id );  // see build_MILP_master()
   bf->set_inner_block( nullptr , false );
   sub->set_f_Block( f_Block );
   }

 /* The Objective of a value-function sub-Block, made in
  * build_convex_master(), is not deleted by the sub-Block, an AbstractBlock
  * deleting no Objective given to it [see Block::set_objective()]: it is
  * deleted here, once the sub-Block has clear()-ed it, and it deletes the
  * BendersBFunction it carries [see FRealObjective::set_function()]. */

 std::vector< Objective * > wobj;
 wobj.reserve( v_wrap.size() );
 for( auto wrap : v_wrap )
  wobj.push_back( wrap->get_objective() );

 if( f_mirror ) {
  /* The master is the copy of (B), which owns the copies of the subproblems
   * and the value-function sub-Block: deleting it disposes of them. A
   * BendersBFunction that is not yet in a value-function sub-Block, as when
   * an exception has come in between [see reformulate()], is deleted here,
   * those sub-Block being made in the order of v_BF. */

  for( Index k = v_wrap.size() ; k < v_BF.size() ; ++k )
   delete v_BF[ k ];

  delete f_mirror;
  f_mirror = nullptr;
  v_wrap.clear();
  }
 else if( f_master == f_Block ) {
  /* The value-function sub-Block have been added to (B): deleting them
   * leaves (B) with the sub-Block it had. */

  auto & nested = f_master->access_nested_Blocks();
  for( auto wrap : v_wrap )
   nested.erase( std::remove( nested.begin() , nested.end() , wrap ) ,
                 nested.end() );

  for( auto wrap : v_wrap )
   delete wrap;

  v_wrap.clear();
  }
 else {
  /* The master is this Solver's own, and so are the BendersBFunction, which
   * nothing else refers to: deleting the master disposes of the lists of the
   * cuts and of the rows of the trust region, which it has been told how to
   * dispose of [see build_MILP_master()], while its Objective is deleted
   * here and the epigraph Variable below, after the replicas of the phase
   * one, whose value functions are on them; (B) has to be un-grafted from
   * it first, or it would be deleted with it.
   *
   * The cuts are Constraint over the x, which are Variable of (B) and
   * survive the master: each of them is emptied here, which is what takes it
   * out of the list of the Constraint the x are active in, since a Variable
   * that kept a cut of a master that is no longer there would hand it to
   * whoever reads (B) next. */

  if( v_cuts ) {
   for( auto & cut : *v_cuts )
    cut.set_function( nullptr , eNoMod );

   v_cuts->clear();
   }

  // the same holds for the rows of the trust region, which are over the x
  if( v_trust ) {
   for( auto & row : *v_trust )
    row.set_function( nullptr , eNoMod );

   v_trust->clear();
   }

  for( auto bf : v_BF )
   delete bf;

  /* (B) goes back to its father, under the lock of (B) [see
   * build_MILP_master()], and with the listener of the father: the master
   * Solver, un-registered above, has told (B) that nobody listens to it.
   * This is only if (B) is still with the master: whoever has moved it
   * since then, say a Solver of its father that gives it back to its own
   * father in between two compute() and takes it to the master again
   * afterwards, has it, and (B) only gets the listener of that father. */

  // there is no master if an exception has come before it was made [see
  // reformulate()]
  if( f_master ) {
   f_master->access_nested_Blocks().clear();
   if( f_Block ) {
    BlockLock lck( f_Block , f_id );
    if( f_Block->get_f_Block() == f_master )
     f_Block->set_f_Block( f_Block_father );
    const auto father = f_Block->get_f_Block();
    if( father && father->anyone_there() )
     f_Block->anyone_there( true );
    }
   const auto mobj = f_master->get_objective();
   delete f_master;
   delete mobj;
   }
  v_cuts = nullptr;
  v_trust = nullptr;
  }

 for( auto obj : wobj )
  delete obj;

 /* The phase-one replicas are this Solver's own, and each of them is owned by
  * the BendersBFunction that took it in: deleting those disposes of both,
  * and the Objective made for a replica that had none goes after it [see
  * build_phase_one()]. */

 for( auto bf : v_BF1 )
  delete bf;

 v_BF1.clear();
 v_phase1_obj.clear();

 // the epigraph Variable, after the value functions of the phase one
 delete v_eta;
 v_eta = nullptr;

 // the replicas at the core point too, before the Variable they are on
 for( auto bf : v_BFP )
  delete bf;
 v_BFP.clear();
 v_core_x.clear();
 v_phase1.clear();
 v_BF1_max_time.clear();

 v_BF.clear();
 v_BF_max_time.clear();
 v_sub.clear();
 f_ignored.clear();
 v_x.clear();
 v_best_sol.clear();  // the epigraph Variable it points to are gone
 v_mx.clear();
 x_index.clear();
 f_master = nullptr;
 f_Block_father = nullptr;
 v_watch.clear();  // after the BendersBFunction they watched
 f_sub_changed = false;
 f_mirror_stale = false;
 f_reformulated = false;
 f_solved = false;

 }  // end( BendersDecompositionSolver::dismantle )

/*--------------------------------------------------------------------------*/
/*------------------------ SOLVING THE Block -------------------------------*/
/*--------------------------------------------------------------------------*/

int BendersDecompositionSolver::compute( bool changedvars )
{
 // the mutex is given back however this method is left, the exceptions
 // included
 std::unique_lock< Solver > self( *this );

 f_start = std::chrono::steady_clock::now();

 /* The reformulation is done by set_Block(), with the parameters the Solver
  * has at that moment: a BlockSolverConfig sets them through its
  * ComputeConfig before it registers the Solver, while a parameter that
  * shapes the reformulation and is changed afterwards does not redo it.
  * Asking for it here does nothing when it is done, and complains when
  * there is no Block. A subproblem that has changed since it was done
  * leaves behind the cuts of the MILP regime and the replicas of the phase
  * one, and then it is done again [see block_handling_type]. */

 /* (B) is lock()-ed, unless the identity of this Solver owns it already,
  * while its changes are followed and the reformulation is dismantled,
  * which puts back what it changed in the subproblems. It is given back
  * before the reformulation is done, which registers to each subproblem
  * its Solver, possibly in other threads, and that Solver locks the
  * subproblem itself; the Solver of the master and of the subproblems lock
  * what they solve as they compute. (B) is locked again when this Solver
  * writes the solution into it and dismantles the reformulation at the
  * end. One that cannot be locked is reported by the return value. */

 if( ! f_Block )
  throw( std::logic_error( "BendersDecompositionSolver::compute: no Block "
                           "is set" ) );

 {
  BlockLock lck( f_Block , f_id );
  if( ! lck )
   return( kBlockLocked );

  follow_Block();

  if( f_reformulated &&
      ( f_mirror_stale ||
	( f_sub_changed &&
	  ( ( f_regime == eMILPMaster ) || ( ! v_BF1.empty() ) ) ) ) )
   dismantle();
  }

 if( ! reformulate() )
  return( kBlockLocked );

 // the changes this Solver makes to the subproblems are none of the above
 struct Computing
 {
  bool & f;
  explicit Computing( bool & flag ) : f( flag ) { f = true; }
  ~Computing() { f = false; }
  } computing( f_computing );

 acquire_master_solver();

 f_solved = false;
 f_recovered = false;
 v_best_sol.clear();

 int status;

 if( f_regime == eMILPMaster ) {
  f_ub = Inf< OFValue >();
  status = solve_MILP_master();
  if( ( ! f_RecoveryBSC.empty() ) &&
      ( ( status == kOK ) || ( status == kLowPrecision ) ) )
   status = recover_upper_bound();
  }
 else {
  /* In the convex regime the master Solver is a bundle-type one, which drives
   * the cutting-plane loop by itself: the linearizations it asks the value
   * functions for *are* the Benders cuts. */

  master_time_limit();
  status = f_master_solver->compute( changedvars );

  f_value = f_master_solver->get_lb();
  f_ub = f_master_solver->get_ub();
  f_rounds = f_master_solver->get_elapsed_iterations();
  f_solved = f_master_solver->has_var_solution();
  if( ( ! f_RecoveryBSC.empty() ) && f_solved &&
      ( ( status == kOK ) || ( status == kLowPrecision ) ) )
   status = recover_upper_bound();
  }

 map_back_solution();

 /* Everything this Solver has assembled around (B) is disposed of, (B) being
  * asked to be a problem of its own out of compute(); the value read out of
  * the master is kept, and the solution is written into the Variable of (B)
  * before the Solver that hold it go, so that both can still be asked for
  * [see get_var_solution()]. */

 if( f_restore == eRestoreBlock ) {
  BlockLock lck( f_Block , f_id );
  if( ! lck )
   return( kBlockLocked );

  // the value functions, and through them the Solver of the subproblems,
  // which are evaluated once more in the convex regime, have the identity
  // of this Solver lent while the solution is written, and so find (B)
  // owned; they get theirs back on every way out of there
  const bool solved = f_solved;
  if( solved ) {
   Solver::LentId lent( v_BF , f_id );
   get_var_solution();
   }
  dismantle();
  f_solved = solved;
  }

 return( status );

 }  // end( BendersDecompositionSolver::compute )

/*--------------------------------------------------------------------------*/
/*------------------------ READING THE SOLUTION ----------------------------*/
/*--------------------------------------------------------------------------*/

Solver::OFValue BendersDecompositionSolver::get_lb( void )
{
 if( ( f_regime == eMILPMaster ) || ( ! f_master_solver ) )
  return( f_value );

 return( f_master_solver->get_lb() );

 }  // end( BendersDecompositionSolver::get_lb )

/*--------------------------------------------------------------------------*/

Solver::OFValue BendersDecompositionSolver::get_ub( void )
{
 // after a recovery the upper bound is the value of the recovered solution,
 // not that of the master, whose value functions are bounds
 if( ( f_regime == eMILPMaster ) || ( ! f_master_solver ) || f_recovered )
  return( f_ub );

 return( f_master_solver->get_ub() );

 }  // end( BendersDecompositionSolver::get_ub )

/*--------------------------------------------------------------------------*/

bool BendersDecompositionSolver::has_var_solution( void )
{
 if( ( f_regime == eMILPMaster ) || ( ! f_master_solver ) )
  return( f_solved );

 return( f_master_solver->has_var_solution() );

 }  // end( BendersDecompositionSolver::has_var_solution )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::get_var_solution( Configuration * solc )
{
 /* The x are written into (B) by the master Solver, which has (B) either as
  * the Block it is attached to or as its only sub-Block; the y^k of each
  * subproblem are written into the inner Block, which holds the very
  * Variable the original sub-Block had. Note that in the MILP regime a
  * Configuration addressing a sub-Block by position refers to the master,
  * where (B) is the first sub-Block. With eRestoreBlock the master and the
  * subproblems are gone after compute(), which has written the solution
  * into (B) already, and there is nothing left to do. */

 // the loop of the MILP regime may have stopped at the solution of the best
 // upper bound rather than at the last one of the master [see v_best_sol]
 if( f_master_solver ) {
  if( v_best_sol.empty() )
   f_master_solver->get_var_solution( solc );
  else
   for( auto & [ v , val ] : v_best_sol )
    v->set_value( val );
  }

 // the master is a copy of (B), whose x take the values of their copies,
 // as do the Variable of (B) itself and of the sub-Block kept in the master
 if( f_mirror && f_master_solver ) {
  for( Index i = 0 ; i < v_x.size() ; ++i )
   v_x[ i ]->set_value( v_mx[ i ]->get_value() );
  auto take = [ this ]( ColVariable & v ) {
   if( auto cp = f_mirror->mirror_of( & v ) )
    v.set_value( cp->get_value() );
   };
  auto vars = [ & ]( const Block * blk , auto & self , bool down ) -> void {
   blk->for_each_variable_group( [ & ]( const BaseGroup & group ) {
     for_each_as_any_of< ColVariable >( group , take ); } );
   if( down )
    for( Index i = 0 ; i < blk->get_number_nested_Blocks() ; ++i )
     self( blk->get_nested_Block( i ) , self , true );
   };
  vars( f_Block , vars , false );
  for( auto k : v_master_block )
   vars( f_Block->get_nested_Block( k ) , vars , true );
  }

 /* A bundle-type master evaluates the value functions at its trial points,
  * the last of which need not be the solution it returns, i.e., its
  * stability center: the y^k read below have to be those of the solution,
  * whence the value functions are evaluated there once more. */

 if( ( f_regime == eConvexMaster ) && f_master_solver )
  for( auto bf : v_BF )
   bf->compute();

 for( auto bf : v_BF )
  if( auto sub = bf->get_inner_block() )
   for( auto slvr : sub->get_registered_solvers() )
    if( slvr->has_var_solution() ) {
     slvr->get_var_solution( solc );
     break;
     }

 }  // end( BendersDecompositionSolver::get_var_solution )

/*--------------------------------------------------------------------------*/

bool BendersDecompositionSolver::has_dual_solution( void )
{
 // in both regimes, that of the Solver of the master, which in the MILP one
 // has it only if the master is continuous; the linearization it gives a
 // Solver above has the constant of the lower bound, which has to be finite,
 // as that of an infeasible (B) or of a bundle-type master need not be
 return( f_master_solver && std::isfinite( get_lb() ) &&
         f_master_solver->has_dual_solution() );

 }  // end( BendersDecompositionSolver::has_dual_solution )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::get_dual_solution( Configuration * solc )
{
 if( ! has_dual_solution() )
  throw( std::logic_error( "BendersDecompositionSolver::get_dual_solution: "
                           "no dual solution is available" ) );

 f_master_solver->get_dual_solution( solc );

 /* The MILP master is the problem times the weight of (B) [see
  * build_MILP_master()], and so are the duals of its rows: those of the
  * rows of (B) are given back in the scale of the value of (B), which is
  * the one of get_lb() and get_ub(), so that the linearization they give to
  * a Solver above, value and slope, is in a single scale. */

 const double wB = f_Block->get_objective_weight();
 if( ( f_regime == eMILPMaster ) && ( wB != 1 ) ) {
  auto unweigh = [ wB ]( RowConstraint & c ) {
   c.set_dual( c.get_dual() / wB );
   };
  f_Block->for_each_constraint_group( [ & ]( const BaseGroup & group ) {
    for_each_as_any_of< FRowConstraint , BoxConstraint >( group ,
							  unweigh ); } );
  }

 /* The convex master is a copy of (B), whose rows have got the duals: each
  * row of (B) that is in the master, i.e., that of (B) itself and of the
  * sub-Block kept there, takes the dual of its copy. */

 if( f_mirror ) {
  auto take = [ this ]( RowConstraint & c ) {
   if( auto cp = f_mirror->mirror_of( & c ) )
    c.set_dual( cp->get_dual() );
   };
  auto rows = [ & ]( const Block * blk , auto & self , bool down ) -> void {
   blk->for_each_constraint_group( [ & ]( const BaseGroup & group ) {
     for_each_as_any_of< FRowConstraint , BoxConstraint >( group ,
                                                           take ); } );
   if( down )
    for( Index i = 0 ; i < blk->get_number_nested_Blocks() ; ++i )
     self( blk->get_nested_Block( i ) , self , true );
   };
  rows( f_Block , rows , false );
  for( auto k : v_master_block )
   rows( f_Block->get_nested_Block( k ) , rows , true );
  }

 }  // end( BendersDecompositionSolver::get_dual_solution )

/*--------------------------------------------------------------------------*/

long BendersDecompositionSolver::get_elapsed_iterations( void ) const
{
 // those of the master Solver, or, once it is gone with the reformulation
 // [see int_BDSlv_Restore], those it had done when it was asked last
 if( ( f_regime == eMILPMaster ) || ( ! f_master_solver ) )
  return( f_rounds );

 return( f_master_solver->get_elapsed_iterations() );

 }  // end( BendersDecompositionSolver::get_elapsed_iterations )

/*--------------------------------------------------------------------------*/

double BendersDecompositionSolver::get_elapsed_time( void ) const
{
 return( std::chrono::duration< double >(
                       std::chrono::steady_clock::now() - f_start ).count() );

 }  // end( BendersDecompositionSolver::get_elapsed_time )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::master_time_limit( void )
{
 if( f_max_time >= Inf< double >() )
  return;

 const double left = std::max( f_max_time - get_elapsed_time() , 0.0 );
 f_master_solver->set_par( dblMaxTime , std::min( f_master_max_time , left ) );

 }  // end( BendersDecompositionSolver::master_time_limit )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::sub_time_limit( BendersBFunction * bf ,
						 double & own )
{
 if( own < 0 ) {
  if( f_max_time >= Inf< double >() )
   return;
  own = bf->get_dbl_par( Function::dblMaxTime );
  }

 // with no time limit of this Solver, the one of the subproblem is given back
 const double left = f_max_time < Inf< double >() ?
  std::max( f_max_time - get_elapsed_time() , 0.0 ) : Inf< double >();
 bf->set_par( Function::dblMaxTime , std::min( own , left ) );

 }  // end( BendersDecompositionSolver::sub_time_limit )

/*--------------------------------------------------------------------------*/
/*------------------------- HANDLING PARAMETERS ----------------------------*/
/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::get_num_int_par( void ) const
{
 // TODO: add the master Solver int parameters once f_master_solver exists
 return( intLastBDSlvPar );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::get_num_dbl_par( void ) const
{
 // TODO: add the master Solver dbl parameters once f_master_solver exists
 return( dblLastBDSlvPar );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::get_num_vint_par( void ) const
{
 return( vintLastBDSlvPar );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::get_num_str_par( void ) const
{
 // TODO: add the master Solver str parameters once f_master_solver exists
 return( strLastBDSlvPar );
 }

/*--------------------------------------------------------------------------*/

int BendersDecompositionSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( int_BDSlv_iBCopy ):    return( 0 );
  case( int_BDSlv_Regime ):    return( eConvexMaster );
  case( int_BDSlv_CutType ):   return( eMultiCut );
  case( int_BDSlv_FeasCut ):   return( eFarkas );
  case( int_BDSlv_MaxRounds ): return( Inf< int >() );
  case( int_BDSlv_Pareto ):    return( eNoPareto );
  case( int_BDSlv_CutNorm ):   return( eNoNorm );
  case( int_BDSlv_PhaseOneWeights ): return( eUnitWeights );
  case( int_BDSlv_Unified ):   return( eNoUnified );
  case( int_BDSlv_Restore ):   return( eKeepReformulation );
  case( intMaxThread ):        return( 1 );
  default:                     return( CDASolver::get_dflt_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double BendersDecompositionSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dbl_BDSlv_CoreMove ): return( 0.5 );
  case( dbl_BDSlv_EpiWeight ): return( 1 );
  case( dbl_BDSlv_ParetoMu ): return( 0.1 );
  case( dblTRRadius ):        return( 0 );
  case( dblCutTol ):          return( 1e-9 );
  case( dblSubLB ):           return( - Inf< double >() );
  default:                    return( CDASolver::get_dflt_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

const std::vector< int > & BendersDecompositionSolver::get_dflt_vint_par(
						      idx_type par ) const
{
 // both empty: the root is the master, its sub-Block are the subproblems and
 // its ColVariable are the complicating ones
 static const std::vector< int > empty;
 if( ( par >= vintLastParCDAS ) && ( par < vintLastBDSlvPar ) )
  return( empty );
 return( CDASolver::get_dflt_vint_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & BendersDecompositionSolver::get_dflt_str_par(
						      idx_type par ) const
{
 static const std::string empty;
 if( ( par >= strLastParCDAS ) && ( par < strLastBDSlvPar ) )
  return( empty );
 return( CDASolver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::int_par_str2idx(
					 const std::string & name ) const
{
 for( idx_type i = 0 ; i < int_pars_BDSlv.size() ; ++i )
  if( name == int_pars_BDSlv[ i ] )
   return( intLastParCDAS + i );
 return( CDASolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::dbl_par_str2idx(
					 const std::string & name ) const
{
 for( idx_type i = 0 ; i < dbl_pars_BDSlv.size() ; ++i )
  if( name == dbl_pars_BDSlv[ i ] )
   return( dblLastParCDAS + i );
 return( CDASolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::vint_par_str2idx(
					 const std::string & name ) const
{
 for( idx_type i = 0 ; i < vint_pars_BDSlv.size() ; ++i )
  if( name == vint_pars_BDSlv[ i ] )
   return( vintLastParCDAS + i );
 return( CDASolver::vint_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::str_par_str2idx(
					 const std::string & name ) const
{
 for( idx_type i = 0 ; i < str_pars_BDSlv.size() ; ++i )
  if( name == str_pars_BDSlv[ i ] )
   return( strLastParCDAS + i );
 return( CDASolver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & BendersDecompositionSolver::int_par_idx2str(
						      idx_type idx ) const
{
 if( ( idx >= intLastParCDAS ) && ( idx < intLastBDSlvPar ) )
  return( int_pars_BDSlv[ idx - intLastParCDAS ] );
 return( CDASolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & BendersDecompositionSolver::dbl_par_idx2str(
						      idx_type idx ) const
{
 if( ( idx >= dblLastParCDAS ) && ( idx < dblLastBDSlvPar ) )
  return( dbl_pars_BDSlv[ idx - dblLastParCDAS ] );
 return( CDASolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & BendersDecompositionSolver::vint_par_idx2str(
						      idx_type idx ) const
{
 if( ( idx >= vintLastParCDAS ) && ( idx < vintLastBDSlvPar ) )
  return( vint_pars_BDSlv[ idx - vintLastParCDAS ] );
 return( CDASolver::vint_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & BendersDecompositionSolver::str_par_idx2str(
						      idx_type idx ) const
{
 if( ( idx >= strLastParCDAS ) && ( idx < strLastBDSlvPar ) )
  return( str_pars_BDSlv[ idx - strLastParCDAS ] );
 return( CDASolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( int_BDSlv_iBCopy ):
   if( value )
    throw( std::invalid_argument( "BendersDecompositionSolver::set_par: "
                                  "int_BDSlv_iBCopy is not implemented, "
                                  "see int_BDSlv_Restore" ) );
   f_iBCopy = value;
   return;
  case( int_BDSlv_Regime ):    f_regime = value;     return;
  case( int_BDSlv_CutType ):   f_cut_type = value;   return;
  case( int_BDSlv_FeasCut ):   f_feas_cut = value;   return;
  case( int_BDSlv_MaxRounds ): f_max_rounds = value; return;
  case( int_BDSlv_Pareto ):    f_pareto = value;     return;
  case( int_BDSlv_CutNorm ):   f_cut_norm = value;   return;
  case( int_BDSlv_PhaseOneWeights ): f_p1_weights = value; return;
  case( int_BDSlv_Unified ):   f_unified = value;    return;
  case( int_BDSlv_Restore ):   f_restore = value;    return;
  case( intMaxThread ):        f_max_thread = value; return;
  default:                     CDASolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dbl_BDSlv_CoreMove ): f_core_move = value; return;
  case( dbl_BDSlv_EpiWeight ): f_epi_weight = value; return;
  case( dbl_BDSlv_ParetoMu ): f_pareto_mu = value; return;
  case( dblTRRadius ):        f_tr_radius = value; return;
  case( dblCutTol ):          f_cut_tol = value;   return;
  case( dblSubLB ):           f_sub_lb = value;    return;
  case( dblRelAcc ):          f_rel_acc = value;   return;
  case( dblMaxTime ):         f_max_time = value;  return;
  default:                    CDASolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::set_par( idx_type par ,
					  std::vector< int > && value )
{
 switch( par ) {
  case( vintMasterBlock ): v_master_block = std::move( value );  return;
  case( vintMasterVars ):  v_master_vars = std::move( value );   return;
  default:                 CDASolver::set_par( par , std::move( value ) );
  }
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::set_par( idx_type par ,
					  const std::string & value )
{
 switch( par ) {
  case( str_BDSlv_MSName ): f_MSName = value;     return;
  case( str_Bsub_BSCfg ):   f_Bsub_BSCfg = value; return;
  case( str_Mstr_BSCfg ):   f_Mstr_BSCfg = value; return;
  case( strRecoveryBSC ):   f_RecoveryBSC = value; return;
  case( strPhaseOneBSC ):   f_PhaseOneBSC = value; return;
  default:                  CDASolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

int BendersDecompositionSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( int_BDSlv_iBCopy ):    return( f_iBCopy );
  case( int_BDSlv_Regime ):    return( f_regime );
  case( int_BDSlv_CutType ):   return( f_cut_type );
  case( int_BDSlv_FeasCut ):   return( f_feas_cut );
  case( int_BDSlv_MaxRounds ): return( f_max_rounds );
  case( int_BDSlv_Pareto ):    return( f_pareto );
  case( int_BDSlv_CutNorm ):   return( f_cut_norm );
  case( int_BDSlv_PhaseOneWeights ): return( f_p1_weights );
  case( int_BDSlv_Unified ):   return( f_unified );
  case( int_BDSlv_Restore ):   return( f_restore );
  case( intMaxThread ):        return( f_max_thread );
  default:                     return( CDASolver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double BendersDecompositionSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dbl_BDSlv_CoreMove ):  return( f_core_move );
  case( dbl_BDSlv_EpiWeight ): return( f_epi_weight );
  case( dbl_BDSlv_ParetoMu ):  return( f_pareto_mu );
  case( dblTRRadius ):         return( f_tr_radius );
  case( dblCutTol ):           return( f_cut_tol );
  case( dblSubLB ):            return( f_sub_lb );
  case( dblRelAcc ):           return( f_rel_acc );
  case( dblMaxTime ):          return( f_max_time );
  default:                     return( CDASolver::get_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

const std::vector< int > & BendersDecompositionSolver::get_vint_par(
						      idx_type par ) const
{
 switch( par ) {
  case( vintMasterBlock ): return( v_master_block );
  case( vintMasterVars ):  return( v_master_vars );
  default:                 return( CDASolver::get_vint_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

const std::string & BendersDecompositionSolver::get_str_par(
						      idx_type par ) const
{
 switch( par ) {
  case( str_BDSlv_MSName ): return( f_MSName );
  case( str_Bsub_BSCfg ):   return( f_Bsub_BSCfg );
  case( str_Mstr_BSCfg ):   return( f_Mstr_BSCfg );
  case( strRecoveryBSC ):   return( f_RecoveryBSC );
  case( strPhaseOneBSC ):   return( f_PhaseOneBSC );
  default:                  return( CDASolver::get_str_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- PROTECTED METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

bool BendersDecompositionSolver::reformulate( void )
{
 static const std::string _prfx = "BendersDecompositionSolver::reformulate: ";

 if( f_reformulated )  // the reformulation is done already
  return( true );

 if( ! f_Block )
  throw( std::logic_error( _prfx + "no Block is set" ) );

 /* (B) is lock()-ed, and with it its sub-Block, while it is read and the
  * subproblems are taken into the BendersBFunction, which makes itself the
  * father of each of them and takes the x out of its rows: whoever reads
  * the Block tree, or claims its sub-Block, under a lock waits for that.
  * The lock is given back however the method is left, and before the
  * Solver of the subproblems are attached, since they lock them. */

 BlockLock lck( f_Block , f_id );
 if( ! lck )
  return( false );

 /* An exception leaves whatever has been done so far to be undone as the
  * whole reformulation is [see dismantle()], (B) given back first: the
  * subproblems get their x and their father back, the Solver attached to
  * them are detached and deleted, and the value functions and the master
  * made so far are deleted. */

 try {
  guts_of_reformulate( lck );
  }
 catch( ... ) {
  lck.unlock();
  f_reformulated = true;
  dismantle();
  throw;
  }

 return( true );

 }  // end( BendersDecompositionSolver::reformulate )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::guts_of_reformulate( BlockLock & lck )
{
 static const std::string _prfx = "BendersDecompositionSolver::reformulate: ";

 // the abstract representation, which no other Solver may have asked for
 f_Block->generate_abstract_variables();
 f_Block->generate_abstract_constraints();
 f_Block->generate_objective();

 /* The complicating Variable x are the ColVariable of the root Block, in the
  * order in which it exposes them: the root is the master, and everything
  * that is not in a sub-Block is first-stage by definition. */

 v_x.clear();
 x_index.clear();

 std::vector< ColVariable * > all;

 auto take = [ & all ]( ColVariable & var ) { all.push_back( & var ); };

 f_Block->for_each_variable_group( [ & take ]( const BaseGroup & group ) {
   group.for_each_as< ColVariable >( take ); } );

 /* Which of them are complicating is a choice, not a property of the Block
  * [see vintMasterVars]: saying nothing means all of them, which is the
  * convention this Solver was written with. */

 if( v_master_vars.empty() )
  v_x = std::move( all );
 else
  for( auto p : v_master_vars ) {
   if( ( p < 0 ) || ( std::size_t( p ) >= all.size() ) )
    throw( std::logic_error( _prfx + "vintMasterVars names the Variable " +
                             std::to_string( p ) + ", which the master does "
                             "not have" ) );
   v_x.push_back( all[ p ] );
   }

 for( Index i = 0 ; i < v_x.size() ; ++i )
  x_index[ v_x[ i ] ] = i;

 if( v_x.empty() )
  throw( std::logic_error( _prfx + "no complicating Variable in the Block" ) );

 // one BendersBFunction per subproblem - - - - - - - - - - - - - - - - - - -

 const Index K = f_Block->get_number_nested_Blocks();
 if( ! K )
  throw( std::logic_error( _prfx + "the Block has no sub-Block, hence "
                           "nothing to project out" ) );

 /* Which sub-Block are subproblems is the other half of the choice [see
  * vintMasterBlock]: the ones the master does not keep for itself. */

 v_sub.clear();
 for( Index k = 0 ; k < K ; ++k )
  if( std::find( v_master_block.begin() , v_master_block.end() , int( k ) )
      == v_master_block.end() )
   v_sub.push_back( k );

 if( v_sub.empty() )
  throw( std::logic_error( _prfx + "vintMasterBlock keeps every sub-Block in "
                           "the master, hence there is nothing to project "
                           "out" ) );

 const Index NS = v_sub.size();

 /* The unified cut is a cut in ( x , eta ), hence it needs the epigraph
  * Variable to exist while the replicas that separate it are built, i.e.,
  * before the master that holds them; and it needs one of them per
  * subproblem, the eta of a subproblem appearing in its own cuts alone. */

 if( ( f_pareto == eSheraliLunday ) && ( f_unified == eNoUnified ) )
  throw( std::invalid_argument( _prfx + "the cut of Sherali and Lunday is "
                                "written for the unified cut only" ) );

 /* In the convex regime the loop is that of the master Solver, which has
  * its own form of each of the following: a single cut is the aggregation
  * of the components, the trust region a stabilization, the rounds its
  * iterations and the scaling of a cut that of the rows of its master; set
  * here, they would do nothing at all, which is better said than done in
  * silence. */

 if( f_regime == eConvexMaster ) {
  auto refuse = [ & ]( const char * par ) {
   throw( std::invalid_argument( _prfx + par + " is a parameter of the "
                                 "MILP regime, in the convex one it is the "
                                 "Solver of the master that is configured" ) );
   };
  if( f_cut_type != eMultiCut )
   refuse( "int_BDSlv_CutType" );
  if( f_max_rounds != Inf< int >() )
   refuse( "int_BDSlv_MaxRounds" );
  if( f_pareto == eSheraliLunday )
   refuse( "int_BDSlv_Pareto" );
  if( f_cut_norm != eNoNorm )
   refuse( "int_BDSlv_CutNorm" );
  if( f_tr_radius > 0 )
   refuse( "dblTRRadius" );
  }

 if( f_unified != eNoUnified ) {
  if( f_regime != eMILPMaster )
   throw( std::invalid_argument( _prfx + "the unified cut needs the MILP "
                                 "regime, the convex one having no epigraph "
                                 "Variable to write it on" ) );

  if( f_cut_type != eMultiCut )
   throw( std::invalid_argument( _prfx + "the unified cut needs un-aggregated "
                                 "cuts, each of them carrying the epigraph "
                                 "Variable of its own subproblem" ) );

  v_eta = new std::vector< ColVariable >( NS );
  for( auto & eta : *v_eta ) {
   eta.is_positive( true );
   eta.set_value( 0 );
   }
  }

 v_BF.assign( NS , nullptr );
 v_sides0.assign( NS , {} );
 v_coeff0.assign( NS , {} );
 v_cns0.assign( NS , {} );

 // the replica is the separation problem of the unified cut, too
 const bool p1 = ( f_feas_cut == ePhaseOne ) || ( f_unified != eNoUnified );

 v_BF1.assign( p1 ? NS : 0 , nullptr );

 // the value functions at the core point [see build_pareto()]
 const bool par = ( f_regime == eConvexMaster ) && ( f_pareto == ePapadakos );
 v_BFP.assign( par ? NS : 0 , nullptr );
 v_core_x.clear();
 v_core_x.resize( par ? NS : 0 );
 v_phase1.assign( p1 ? NS : 0 , nullptr );

 v_BF_max_time.assign( NS , -1 );
 v_BF1_max_time.assign( p1 ? NS : 0 , -1 );

 /* Once its Variable are projected out, a subproblem is no longer a part of
  * the master problem, but it is still a sub-Block of (B): it is the master
  * Solver that has to be told not to look at it. */

 f_ignored.clear();

 /* The convex master is a copy of (B) [see build_convex_master()], taken
  * before the x leave the subproblems: the value functions are written in
  * the copies of the x, which are what the master Solver reads, and the
  * copies of the subproblems are ignored as the subproblems are. Being a
  * Block of its own, the master keeps what happens in it, e.g., the changes
  * of the value functions while the master Solver evaluates them, from
  * reaching the other Solver of (B) and those above it, as the master of the
  * MILP regime does by having (B) grafted into it. A copy that is only a
  * relaxation of (B) is no master of (B). */

 v_mx = v_x;
 if( f_regime == eConvexMaster ) {
  // the sub-Block the master keeps are copied into the root of the copy,
  // which is what a master Solver reading its Block as the root and one
  // component per sub-Block needs [see AbstractBlock::mirror()]
  f_mirror = new AbstractBlock;
  f_mirror->mirror( f_Block , std::vector< Index >( v_master_block.begin() ,
                                                    v_master_block.end() ) );
  if( ! f_mirror->get_mirror_issues().empty() ) {
   const auto why = f_mirror->get_mirror_issues().front();
   delete f_mirror;
   f_mirror = nullptr;
   throw( std::logic_error( _prfx + "the convex master is a copy of the "
                            "Block, which cannot be copied: " + why ) );
   }
  for( auto & x : v_mx )
   x = f_mirror->mirror_of( x );

  // the master Solver numbers the x as the LinearFunction of the Objective
  // of the master lists them, and wants each value function to list its x
  // in that order [see BundleSolver::set_Block()]: the x are sorted by
  // their position there, those it does not have going last, as they were
  sort_x_as_objective();
  }

 for( Index k = 0 ; k < NS ; ++k ) {
  f_ignored.insert( f_mirror ?
                    f_mirror->mirror_of_Block(
                                     f_Block->get_nested_Block( v_sub[ k ] ) )
                    : f_Block->get_nested_Block( v_sub[ k ] ) );
  build_BendersBFunction( k );
  }

 lck.unlock();

 /* Each subproblem needs a Solver of its own, since evaluating the value
  * function means solving it: which one is a Configuration matter, so that
  * heterogeneous subproblems can be dealt with. Giving a subproblem its
  * Solver (which loads the subproblem into it) touches nothing but its own
  * sub-Block, as evaluating it does [see compute()], so that the
  * subproblems get their Solver in f_max_thread threads; the Solver are
  * then recorded in the order of the subproblems. The replicas of the
  * phase one get theirs from strPhaseOneBSC, if given. */

 const std::string & p1cfg = f_PhaseOneBSC.empty() ? f_Bsub_BSCfg
                                                    : f_PhaseOneBSC;

 if( ! ( f_Bsub_BSCfg.empty() && p1cfg.empty() ) ) {
  std::vector< Block * > subs;
  std::vector< const std::string * > cfgs;
  if( ! f_Bsub_BSCfg.empty() )
   for( auto bf : v_BF ) {
    subs.push_back( bf->get_inner_block() );
    cfgs.push_back( & f_Bsub_BSCfg );
    }
  if( ! f_Bsub_BSCfg.empty() )
   for( auto bf : v_BFP ) {
    subs.push_back( bf->get_inner_block() );
    cfgs.push_back( & f_Bsub_BSCfg );
    }
  if( ! p1cfg.empty() )
   for( auto bf : v_BF1 )
    if( bf ) {
     subs.push_back( bf->get_inner_block() );
     cfgs.push_back( & p1cfg );
     }

  std::vector< std::vector< std::pair< Block * , Solver * > > >
   attached( subs.size() );
  // recorded also if any of them throws, for dismantle() to detach them
  auto record = [ & ]( void ) {
   for( auto & a : attached )
    v_sub_solvers.insert( v_sub_solvers.end() , a.begin() , a.end() );
   };
  try {
   parallel_for( subs.size() , max_thread( f_max_thread ) ,
                 [ & ]( std::size_t k ) {
                  apply_BSCfg( subs[ k ] , *cfgs[ k ] , attached[ k ] ); } );
   }
  catch( ... ) {
   record();
   throw;
   }
  record();
  }

 // assemble the master- - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( f_regime == eConvexMaster )
  build_convex_master();
 else
  build_MILP_master();

 /* Each value function is watched from now on, in between its Observer, if
  * any, and itself: a change of its subproblem out of compute() makes the
  * next one do the reformulation again [see block_handling_type]. */

 v_watch.clear();
 v_watch.reserve( v_BF.size() );
 for( auto bf : v_BF ) {
  v_watch.push_back(
    std::make_unique< SubproblemWatch >( this , bf->get_Observer() ) );
  bf->register_Observer( v_watch.back().get() );
  }

 f_sub_changed = false;
 f_reformulated = true;

 }  // end( BendersDecompositionSolver::guts_of_reformulate )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::sort_x_as_objective( void )
{
 auto obj = memo_cast< FRealObjective * >( f_mirror->get_objective() );
 auto lf = obj ? memo_cast< LinearFunction * >( obj->get_function() )
               : nullptr;
 if( ! lf )
  return;

 std::map< const ColVariable * , Index > pos;
 Index p = 0;
 for( auto it = std::as_const( lf )->begin() ;
      it != std::as_const( lf )->end() ; ++it )
  pos.emplace( static_cast< const ColVariable * >( & ( *it ) ) , p++ );

 const auto rank = [ & pos ]( const ColVariable * x ) {
  const auto it = pos.find( x );
  return( it == pos.end() ? Inf< Index >() : it->second );
  };

 std::vector< Index > perm( v_mx.size() );
 for( Index i = 0 ; i < perm.size() ; ++i )
  perm[ i ] = i;
 std::stable_sort( perm.begin() , perm.end() , [ & ]( Index a , Index b ) {
  return( rank( v_mx[ a ] ) < rank( v_mx[ b ] ) ); } );

 std::vector< ColVariable * > x( perm.size() );
 std::vector< ColVariable * > mx( perm.size() );
 for( Index i = 0 ; i < perm.size() ; ++i ) {
  x[ i ] = v_x[ perm[ i ] ];
  mx[ i ] = v_mx[ perm[ i ] ];
  }
 v_x = std::move( x );
 v_mx = std::move( mx );

 x_index.clear();
 for( Index i = 0 ; i < v_x.size() ; ++i )
  x_index[ v_x[ i ] ] = i;
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::follow_Block( void )
{
 Lst_sp_Mod mods;
 {
  FlagLock lck( f_mod_lock );
  mods.splice( mods.end() , v_mod );
  }

 /* The MILP master has (B) grafted into it, and its Solver has been told of
  * every change of (B) already. The convex master is a copy of (B), which
  * would silently be another problem if (B) changed and the copy did not,
  * e.g., when (B) is a subproblem of a Benders decomposition above this one
  * and the sides of the rows coupling it to the master above change at
  * each evaluation: the copy is changed as (B) is, its changes reaching the
  * master Solver, and a change it cannot follow has the reformulation done
  * again. The changes of the subproblems, those this Solver makes while it
  * computes comprised, are the business of the value functions. */

 if( ( ! f_mirror ) || f_mirror_stale )
  return;

 for( const auto & mod : mods )
  if( of_master( mod.get() ) &&
      ( ! f_mirror->mirror_forward_Modification( mod.get() , eModBlck ) ) ) {
   f_mirror_stale = true;
   return;
   }

 }  // end( BendersDecompositionSolver::follow_Block )

/*--------------------------------------------------------------------------*/

bool BendersDecompositionSolver::of_master( const Modification * mod ) const
{
 if( auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
  for( const auto & sm : gm->sub_Modifications() )
   if( of_master( sm.get() ) )
    return( true );
  return( false );
  }

 // the sub-Block of (B) the change is in, if not (B) itself
 const Block * b = mod->get_Block();
 while( b && ( b != f_Block ) && ( b->get_f_Block() != f_Block ) )
  b = b->get_f_Block();
 if( ! b )
  return( false );
 if( b == f_Block )
  return( true );

 for( Index k = 0 ; k < f_Block->get_number_nested_Blocks() ; ++k )
  if( f_Block->get_nested_Block( k ) == b )
   return( std::find( v_sub.begin() , v_sub.end() , k ) == v_sub.end() );
 return( false );

 }  // end( BendersDecompositionSolver::of_master )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::build_BendersBFunction( Index k )
{
 static const std::string _prfx =
                  "BendersDecompositionSolver::build_BendersBFunction: ";

 auto sub = f_Block->get_nested_Block( v_sub[ k ] );

 /* The sign of the linearization of the value function is read off the sense
  * of the Objective of the subproblem, hence a subproblem with no Objective
  * (or one whose sense is not set) silently gives cuts with the wrong sign;
  * it is rejected here rather than at the first evaluation. */

 if( sub->get_objective_sense() == Objective::eUndef )
  throw( std::invalid_argument( _prfx + "sub-Block " +
                                std::to_string( v_sub[ k ] ) +
                                " has no Objective, or its sense is not "
                                "set" ) );

 BendersBFunction::MultiVector A;
 BendersBFunction::RealVector b;
 BendersBFunction::ConstraintVector cns;
 BendersBFunction::ConstraintSideVector sides;

 /* The coupling of a subproblem to the master is whatever term in x appears
  * in its Constraint: each such Constraint gives one row of the affine
  * mapping, the x terms are stripped out of it and the mapping puts them
  * back into its side(s) at each evaluation of the value function.
  *
  * BendersBFunction *replaces* the side with A x + b, hence A is the
  * *opposite* of the coefficient the Constraint had, and b is the side it
  * has now: F^k x + E^k( y ) <= u becomes E^k( y ) <= u - F^k x. */

 Subset cpl;        // the positions, in scanning order, of the coupling ones
 Index scanned = 0;

 // the sides each coupling Constraint has now, which is what it is given
 // back when the reformulation is undone [see dismantle()]
 auto & sd0 = v_sides0[ k ];
 sd0.clear();
 auto & cf0 = v_coeff0[ k ];
 cf0.clear();
 auto & cn0 = v_cns0[ k ];
 cn0.clear();

 auto scan = [ & ]( FRowConstraint & con ) {
  const Index pos = scanned++;
  auto lf = dynamic_cast< LinearFunction * >( con.get_function() );
  if( ! lf )
   return;

  Subset nms;             // the positions of the x terms in the Function
  std::vector< ColVariable * > rmv;   // and the x themselves
  LinearFunction::v_coeff_pair removed;   // with their coefficients
  BendersBFunction::RealVector row;

  Index i = 0;
  for( auto & cp : lf->get_v_var() ) {
   auto xit = x_index.find( static_cast< const ColVariable * >( cp.first ) );
   if( xit != x_index.end() ) {
    if( row.empty() )
     row.assign( v_x.size() , 0 );
    // the coefficient the Solver of (B) would see [see x_weight()]
    row[ xit->second ] -= cp.second * x_weight( xit->second );
    nms.push_back( i );
    rmv.push_back( v_x[ xit->second ] );
    removed.emplace_back( v_x[ xit->second ] , cp.second );
    }
   ++i;
   }

  if( row.empty() )   // no x in this Constraint, it is not a coupling one
   return;

  const bool lhs = ( con.get_lhs() > - Inf< double >() );
  const bool rhs = ( con.get_rhs() < Inf< double >() );

  if( ! ( lhs || rhs ) )   // a Constraint with no side at all
   return;

  A.push_back( std::move( row ) );
  b.push_back( lhs ? con.get_lhs() : con.get_rhs() );
  sd0.emplace_back( con.get_lhs() , con.get_rhs() );
  cf0.push_back( std::move( removed ) );
  cn0.push_back( & con );
  cns.push_back( & con );
  cpl.push_back( pos );
  sides.push_back( ( lhs && rhs ) ? BendersBFunction::eBoth
                                  : ( lhs ? BendersBFunction::eLHS
                                          : BendersBFunction::eRHS ) );

  /* The x terms leave the Constraint, which is what makes the subproblem a
   * problem in y alone. No Modification is issued: a Solver of the
   * subproblem does not exist yet, being attached to it once the
   * reformulation is done and reading it as it is then, while a Solver of
   * (B) that did exist would be told of a change that is none of its
   * business, this Solver undoing it before anybody is asked anything [see
   * block_handling_type]. What the Modification would do besides telling,
   * i.e., taking the Constraint out of the ones the Variable is active in,
   * is done here, since a Solver building its model by columns reads a
   * Variable's rows from that registration. */

  lf->remove_variables( std::move( nms ) , true , eNoMod );

  for( auto xi : rmv )
   xi->remove_active( & con );
  };

 sub->for_each_constraint_group( [ & scan ]( const BaseGroup & group ) {
   group.for_each_as< FRowConstraint >( scan ); } );

 /* The phase one is built before the mapping is handed over, it being built
  * on the same one. */

 if( ! v_BF1.empty() ) {
  std::vector< int > isides( sides.size() );
  for( Index i = 0 ; i < sides.size() ; ++i )
   isides[ i ] = int( sides[ i ] );
  build_phase_one( k , cpl , A , b , isides );
  }

 // so is the replica at the core point
 if( ! v_BFP.empty() )
  build_pareto( k , A , b , cns , sides );

 v_BF[ k ] = new BendersBFunction(
  sub , BendersBFunction::VarVector( v_mx ) , std::move( A ) , std::move( b ) ,
  std::move( cns ) , std::move( sides ) , nullptr );
 v_BF[ k ]->set_global_lower_bound( f_sub_lb );
 if( f_log )  // the log of its Solver [see set_log()]
  v_BF[ k ]->set_inner_log( f_log );

 if( ! v_BFP.empty() )
  v_BF[ k ]->set_pareto( v_BFP[ k ] , f_core_move );

 // in the convex regime the cut of the phase one reaches the master Solver
 // as the vertical linearization of the value function, before the
 // unbounded dual direction when it is the feasibility cut that is asked
 // for, as the MILP regime takes it [see add_feasibility_cut()]
 if( ( f_regime == eConvexMaster ) && ( ! v_BF1.empty() ) )
  v_BF[ k ]->set_phase_one( v_BF1[ k ] , f_feas_cut == ePhaseOne );

 // the no-good cut is the vertical linearization of the value function, in
 // both regimes, and the cut of the integer L-shaped method its diagonal
 // one where the subproblem Solver gives no dual solution, as it is by
 // default [see BendersBFunction::intNoGood]
 if( f_feas_cut == eCombinatorial )
  v_BF[ k ]->set_par( BendersBFunction::intNoGood , 3 );

 }  // end( BendersDecompositionSolver::build_BendersBFunction )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::build_pareto(
                       Index k , const BendersBFunction::MultiVector & A ,
                       const BendersBFunction::RealVector & b ,
                       const BendersBFunction::ConstraintVector & cns ,
                       const BendersBFunction::ConstraintSideVector & sides )
{
 auto sub = f_Block->get_nested_Block( v_sub[ k ] );

 // a copy that is a relaxation of the subproblem has a smaller value
 // function, whose cuts are still valid, only weaker
 auto rep = new AbstractBlock();
 rep->mirror( sub );
 for( auto & issue : rep->get_mirror_issues() )
  if( f_log )
   *f_log << "BendersDecompositionSolver: the replica at the core point of "
          << "sub-Block " << v_sub[ k ] << " is a relaxation, " << issue
          << std::endl;

 BendersBFunction::ConstraintVector rc;
 rc.reserve( cns.size() );
 for( auto c : cns )
  rc.push_back( rep->mirror_of( c ) );

 /* The core point starts wherever the x are now, which is where whoever
  * built the model left them, as in the MILP regime [see
  * cut_strengthening_type]. */

 const Index nx = v_mx.size();
 v_core_x[ k ] = std::make_unique< std::vector< ColVariable > >( nx );
 BendersBFunction::VarVector vx;
 vx.reserve( nx );
 for( Index i = 0 ; i < nx ; ++i ) {
  auto & c = ( *v_core_x[ k ] )[ i ];
  c.set_value( v_mx[ i ]->get_value() );
  vx.push_back( & c );
  }

 v_BFP[ k ] = new BendersBFunction( rep , std::move( vx ) ,
                                    BendersBFunction::MultiVector( A ) ,
                                    BendersBFunction::RealVector( b ) ,
                                    std::move( rc ) ,
                                    BendersBFunction::ConstraintSideVector(
                                                                   sides ) ,
                                    nullptr );
 v_BFP[ k ]->set_global_lower_bound( f_sub_lb );
 if( f_log )  // the log of its Solver [see set_log()]
  v_BFP[ k ]->set_inner_log( f_log );

 }  // end( BendersDecompositionSolver::build_pareto )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::build_phase_one( Index k ,
                       const Subset & cpl ,
                       const std::vector< std::vector< double > > & A ,
                       const std::vector< double > & b ,
                       const std::vector< int > & sides )
{
 static const std::string _prfx =
                        "BendersDecompositionSolver::build_phase_one: ";

 auto sub = f_Block->get_nested_Block( v_sub[ k ] );

 /* The replica of the subproblem is the copy of its abstract representation
  * that any Block can be asked for [see AbstractBlock::mirror()], hence it
  * is the subproblem and not something assembled here out of the pieces of
  * it that this Solver happens to know how to read; the copy also says which
  * of its Constraint is the copy of which, which is how the coupling ones
  * are found below. What the phase one adds to it is one slack per side a
  * coupling Constraint can be violated on, and the Objective that minimizes
  * their sum in place of the one of the subproblem. */

 auto rep = new AbstractBlock();
 rep->mirror( sub );

 /* A Constraint the copy could not reproduce makes the phase one a
  * relaxation of the subproblem, which still cuts no feasible x but yields a
  * weaker cut: it is said rather than left to be found out from the
  * numbers. */

 for( auto & issue : rep->get_mirror_issues() )
  if( f_log )
   *f_log << "BendersDecompositionSolver: the phase one of sub-Block "
          << v_sub[ k ] << " is a relaxation, " << issue << std::endl;

 // the coupling Constraint of the subproblem, in the order cpl gives them
 std::vector< FRowConstraint * > orig( cpl.size() , nullptr );
 Index pos = 0 , nxt = 0;

 auto scan = [ & ]( FRowConstraint & con ) {
  if( ( nxt < cpl.size() ) && ( pos == cpl[ nxt ] ) )
   orig[ nxt++ ] = & con;
  ++pos;
  };

 sub->for_each_constraint_group( [ & scan ]( const BaseGroup & group ) {
   group.for_each_as< FRowConstraint >( scan ); } );

 /* The deepest cut bounds the coefficients of the cut rather than the
  * multipliers, which is a bound on an image of them: what that is, here, is
  * the displacement of ( x , eta ) that the rows are allowed instead of the
  * violation the slacks allow [see unified_cut_type]. Each column of the
  * mapping therefore gets a pair of nonnegative Variable, the positive and
  * the negative part of the displacement along it, and the sum of the pairs
  * is the Objective. */

 /* The normalization of the literature is one equation and not a box, and
  * what that is, here, is one slack for all the rows instead of one per row:
  * the column of that slack is the equation, the weight it enters each row
  * with is the coefficient of that row in it, and its cost is the Objective
  * [see phase_one_weight_type]. */

 const bool deepest = ( f_unified == eDeepest );
 const bool oneslack = ( ! deepest ) && ( f_p1_weights == eStaticBSWeights );
 const Index nx = v_x.size();

 auto sl = new std::vector< ColVariable >( deepest  ? 2 * ( nx + 1 ) :
                                           oneslack ? 1
                                                    : 2 * cpl.size() );
 for( auto & s : *sl )
  s.is_positive( true , eNoMod );

 // the replica disposes of the containers made here, as an AbstractBlock
 // deletes only those it is told how to [see BaseGroup::set_storage_deleter()]
 rep->add_static_variable( *sl , deepest ? "d" : "s" );
 rep->get_static_variable_groups().back()->set_storage_deleter(
					     [ sl ]( void ) { delete sl; } );

 BendersBFunction::ConstraintVector cns;
 BendersBFunction::MultiVector A1;
 BendersBFunction::RealVector b1;
 BendersBFunction::ConstraintSideVector sides1;

 // the costs of the slacks, one per side as the slacks themselves
 std::vector< double > w( sl->size() , 1 );

 for( Index i = 0 ; i < cpl.size() ; ++i ) {
  if( ! orig[ i ] )
   continue;

  auto cp = dynamic_cast< FRowConstraint * >( rep->mirror_of( orig[ i ] ) );
  if( ! cp )
   continue;

  auto lf = dynamic_cast< LinearFunction * >( cp->get_function() );
  if( ! lf )
   continue;

  // the cost of the slacks of this row [see phase_one_weight_type]; the
  // deepest cut has no slacks, hence no cost of them to choose, and the
  // single-slack one has a weight per row in place of a cost per row
  if( ( ! deepest ) && ( f_p1_weights == eRowNormWeights ) ) {
   double n2 = 0;
   for( Index j = 0 ; j < lf->get_num_active_var() ; ++j )
    n2 += lf->get_coefficient( j ) * lf->get_coefficient( j );
   for( auto a : A[ i ] )
    n2 += a * a;
   if( n2 > 0 )
    w[ 2 * i ] = w[ 2 * i + 1 ] = 1 / std::sqrt( n2 );
   }

  const bool lhs = ( sides[ i ] != int( BendersBFunction::eRHS ) );
  const bool rhs = ( sides[ i ] != int( BendersBFunction::eLHS ) );

  /* The slack helps the side it is given to: + on a >=, - on a <=. It is
   * added issuing the Modification, although no Solver is there yet to get
   * it: the Constraint registers itself with a Variable coming in only when
   * it receives it, and a Solver building its model by columns reads a
   * Variable's rows from that registration, so a slack added without it
   * would sit in the row and be left out of the model.
   *
   * The displacement of the deepest cut goes in the same way and through the
   * row of the mapping: moving x by d moves the side of this row by A_i d,
   * which on the other side of it is - A_i d, and both sides move together,
   * a displacement being a displacement and not a violation.
   *
   * The single slack goes in with the weight of the row, the sum of the row
   * of the mapping, taken in absolute value: what the equation asks is that
   * the multipliers weigh one all together, so a negative weight would not
   * be an equation over a simplex. A row that weighs zero does not get it,
   * and is therefore a row that nothing can relax. */
  if( deepest )
   for( Index j = 0 ; j < A[ i ].size() ; ++j ) {
    if( A[ i ][ j ] == 0 )
     continue;
    lf->add_variable( & (*sl)[ 2 * j ]     , - A[ i ][ j ] );
    lf->add_variable( & (*sl)[ 2 * j + 1 ] ,   A[ i ][ j ] );
    }
  else
   if( oneslack ) {
    double om = 0;
    for( auto a : A[ i ] )
     om += a;
    om = std::abs( om );

    if( om > 0 )
     lf->add_variable( & (*sl)[ 0 ] , lhs ? om : - om );
    }
   else {
    if( lhs )
     lf->add_variable( & (*sl)[ 2 * i ] , 1 );
    if( rhs )
     lf->add_variable( & (*sl)[ 2 * i + 1 ] , -1 );
    }

  cp->set_lhs( lhs ? orig[ i ]->get_lhs() : - Inf< double >() , eNoMod );
  cp->set_rhs( rhs ? orig[ i ]->get_rhs() : Inf< double >() , eNoMod );

  cns.push_back( cp );
  A1.push_back( A[ i ] );
  b1.push_back( b[ i ] );
  sides1.push_back( BendersBFunction::ConstraintSide( sides[ i ] ) );
  }

 /* What the unified cut adds is one more row that can be violated, the
  * epigraph inequality c^T y <= eta: its slack is the multiplier pi_0 of the
  * literature, its cost is the normalization of that multiplier [see
  * unified_cut_type and dbl_BDSlv_EpiWeight], and eta reaches the row the
  * way x reaches the coupling ones, i.e., through the mapping, which is what
  * makes the linearization of the phase one a cut in ( x , eta ). */

 /* The Objective of a Block is the sum of its own and of those of the Block
  * it is made of, hence the cost of the subproblem is scattered over the tree
  * of the replica, and the phase one, which has to measure the violation of
  * the coupling Constraint and nothing else, has to get rid of all of them
  * and not of the one of the root alone. They are emptied here, and their
  * sum is collected while they are, the unified cut needing it to write the
  * epigraph inequality. */

 LinearFunction::v_coeff_pair ocp;
 double oct = 0;
 bool nonlinear = false;
 std::vector< ColVariable * > root_x;  // those of the Objective of the root

 // each Objective with its weight [see Block::set_objective_weight()],
 // the product of the weights from the replica down to its Block, that of
 // the replica comprised, as the BendersBFunction of the subproblem has it
 std::function< void( Block * , double ) > strip = [ & ]( Block * b ,
							   double w ) {
  if( auto ob = dynamic_cast< FRealObjective * >( b->get_objective() ) ) {
   if( auto lf = dynamic_cast< LinearFunction * >( ob->get_function() ) ) {
    for( auto & vp : lf->get_v_var() ) {
     ocp.emplace_back( const_cast< ColVariable * >( vp.first ) ,
                       w * vp.second );
     if( b == rep )
      root_x.push_back( const_cast< ColVariable * >( vp.first ) );
     }
    oct += w * lf->get_constant_term();
    }
   else
    if( ob->get_function() )
     nonlinear = true;

   ob->set_function( new LinearFunction() , eNoMod );
   }

  for( Index i = 0 ; i < b->get_number_nested_Blocks() ; ++i )
   strip( b->get_nested_Block( i ) ,
          w * b->get_nested_Block( i )->get_objective_weight() );
  };

 strip( rep , rep->get_objective_weight() );

 ColVariable * s0 = nullptr;

 if( f_unified != eNoUnified ) {
  if( sub->get_objective_sense() != Objective::eMin )
   throw( std::invalid_argument( _prfx + "the unified cut needs a minimising "
                                 "sub-Block, the epigraph of a maximising "
                                 "one lying on the other side" ) );

  if( nonlinear )
   throw( std::invalid_argument( _prfx + "the unified cut needs a linear "
                                 "Objective in sub-Block " +
                                 std::to_string( v_sub[ k ] ) ) );

  LinearFunction::v_coeff_pair cp( ocp );

  if( deepest ) {
   // eta reaches this row through the last column of the mapping, so its
   // displacement is the pair of that column
   cp.emplace_back( & (*sl)[ 2 * nx ]     , -1 );
   cp.emplace_back( & (*sl)[ 2 * nx + 1 ] ,  1 );
   }
  else
   if( oneslack )
    // the weight of this row in the equation is the omega_0 of the static
    // cut, which is one
    cp.emplace_back( & (*sl)[ 0 ] , -1 );
   else {
    auto s0v = new std::vector< ColVariable >( 1 );
    s0 = & s0v->front();
    s0->is_positive( true , eNoMod );
    rep->add_static_variable( *s0v , "s0" );
    rep->get_static_variable_groups().back()->set_storage_deleter(
					   [ s0v ]( void ) { delete s0v; } );

    cp.emplace_back( s0 , -1 );   // the slack helps the <= side
    }

  auto epiv = new std::vector< FRowConstraint >( 1 );
  auto epi = & epiv->front();
  epi->set_function( new LinearFunction( std::move( cp ) ) );
  epi->set_lhs( - Inf< double >() , eNoMod );
  epi->set_rhs( 0 , eNoMod );     // the mapping writes eta - c_0 here
  rep->add_static_constraint( *epiv , "epi" );
  rep->get_static_constraint_groups().back()->set_storage_deleter(
					 [ epiv ]( void ) { delete epiv; } );

  for( auto & row : A1 )   // the coupling rows do not see eta
   row.push_back( 0 );

  BendersBFunction::RealVector erow( v_x.size() + 1 , 0 );
  erow.back() = 1;

  A1.push_back( std::move( erow ) );
  b1.push_back( - oct );
  cns.push_back( epi );
  sides1.push_back( BendersBFunction::eRHS );
  }

 /* The total weighted violation, which is what the phase one minimizes; for
  * the deepest cut the same sum is the l1 norm of the displacement, every
  * pair costing one, hence the distance of ( x , eta ) from the epigraph.
  * The Variable of the Objective of the root of the subproblem stay in it,
  * in the same order, with a zero coefficient: a bundle-type Solver of the
  * replica wants its linear part to list all the Variable its components
  * are active in, as the Objective of a nested Benders form does [see
  * TwoStageStochasticBlock::add_Benders_objective()], and a nested
  * subproblem has its value functions active in them. */

 auto olf = new LinearFunction();
 for( auto x : root_x )
  if( olf->is_active( x ) == Inf< Index >() )
   olf->add_variable( x , 0 , eNoMod );
 for( Index j = 0 ; j < sl->size() ; ++j )
  olf->add_variable( & (*sl)[ j ] , w[ j ] , eNoMod );

 if( s0 )
  olf->add_variable( s0 , f_epi_weight , eNoMod );

 /* The Objective the copy took from the subproblem is the copy's own, which
  * deletes it [see AbstractBlock::mirror()]: it is given the new Function,
  * the old one going. Only a copy that could not take it gets one made
  * here, which outlives the copy and is deleted in dismantle(). */

 if( auto obj = dynamic_cast< FRealObjective * >( rep->get_objective() ) ) {
  obj->set_function( olf , eNoMod , true );
  obj->set_sense( Objective::eMin , eNoMod );
  }
 else {
  auto nobj = new FRealObjective( rep , olf );
  nobj->set_sense( Objective::eMin , eNoMod );
  rep->set_objective( nobj , eNoMod );
  v_phase1_obj.emplace_back( nobj );
  }

 // the x the master Solver moves, as those of the value function
 BendersBFunction::VarVector vx1( v_mx );
 if( f_unified != eNoUnified )   // the unified cut is a cut in ( x , eta )
  vx1.push_back( & (*v_eta)[ k ] );

 v_phase1[ k ] = rep;
 v_BF1[ k ] = new BendersBFunction( rep , std::move( vx1 ) ,
                                    std::move( A1 ) , std::move( b1 ) ,
                                    std::move( cns ) , std::move( sides1 ) ,
                                    nullptr );
 if( f_log )  // the log of its Solver [see set_log()]
  v_BF1[ k ]->set_inner_log( f_log );

 }  // end( BendersDecompositionSolver::build_phase_one )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::build_convex_master( void )
{
 /* The master is the copy of (B) [see reformulate()]: it already has the
  * complicating Variable, the first-stage Constraint and the linear part
  * d( x ) of the Objective, which is exactly what it means for it to be the
  * master. What changes is what hangs below it: the subproblems, which now
  * live inside the
  * BendersBFunction, are replaced by one sub-Block per value function, each
  * with no Variable and no Constraint and an Objective that *is* the value
  * function. This is the structure a bundle-type Solver expects of a
  * sum-function: a linear term at the root plus one C05Function component
  * per sub-Block.
  *
  * The copies of the subproblems are not removed from it: they are the
  * sub-Block the master Solver is told to ignore [see
  * acquire_master_solver()], and the value-function sub-Block are simply
  * added next to them. */

 f_master = f_mirror;

 const bool mx = f_master->get_objective() &&
                 ( f_master->get_objective()->get_sense() == Objective::eMax );

 v_wrap.clear();
 v_wrap.reserve( v_BF.size() );

 for( auto bf : v_BF ) {
  auto wrap = new AbstractBlock( f_master );
  auto obj = new FRealObjective( wrap , bf );
  obj->set_sense( mx ? Objective::eMax : Objective::eMin , eNoMod );
  wrap->set_objective( obj , eNoMod );
  f_master->add_nested_Block( wrap );
  v_wrap.push_back( wrap );
  }

 }  // end( BendersDecompositionSolver::build_convex_master )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::build_MILP_master( void )
{
 static const std::string _prfx =
                         "BendersDecompositionSolver::build_MILP_master: ";

 /* What the MILP regime adds to (B) are the epigraph Variable and the cuts,
  * neither of which belongs to (B): the master is therefore a Block of this
  * Solver's own, holding them, into which (B) is grafted as its only
  * sub-Block. The master Solver reads the x, the first-stage Constraint X
  * and the Objective d( x ) out of (B), which is left exactly as it is: its
  * Objective is not touched, hence it can be of whatever kind the master
  * Solver takes, linear as in the combinatorial problems the method is
  * classically applied to, or quadratic as whenever the master carries a
  * regularisation term. */

 if( f_Block->get_objective_sense() != Objective::eMin )
  throw( std::logic_error( _prfx + "only a minimising master is supported, "
                           "the epigraph Variable of a maximising one taking "
                           "an initial bound that is problem-dependent" ) );

 /* The father of (B) is written under the lock of (B), as it is read by
  * add_Modification() of whoever changes (B) in another thread, who owns it
  * meanwhile: if the lock fails, (B) is held in this thread already, and no
  * other thread can be changing it. */

 BlockLock lck( f_Block , f_id );
 f_Block_father = f_Block->get_f_Block();
 f_master = new MILPMaster( f_Block , f_Block_father );
 f_master->add_nested_Block( f_Block );
 lck.unlock();

 /* One epigraph Variable per subproblem, or a single one for all of them if
  * the cuts are aggregated. They are bounded below by zero, which is what
  * keeps the very first master bounded: this takes the value functions to be
  * non-negative, which is the case of the transportation-like subproblems
  * the method is meant for, and is checked at each round, since a cut is
  * generated whenever the epigraph Variable is below the value function. */

 const Index neta = ( f_cut_type == eSingleCut ) ? 1 : v_BF.size();

 if( ! v_eta ) {   // the unified cut has built them already
  v_eta = new std::vector< ColVariable >( neta );
  for( auto & eta : *v_eta ) {
   eta.is_positive( true );
   eta.set_value( 0 );
   }
  }

 f_master->add_static_variable( *v_eta , "eta" );

 /* The epigraph Variable enter the Objective linearly and with coefficient
  * one: since the Objective of the whole master is the sum of those of the
  * Block it is made of, this is an Objective of the master Block alone, and
  * the one of (B) stays what it was. */

 /* The master Solver sees (B) as a sub-Block of the master, hence with the
  * weight of its Objective [see Block::set_objective_weight()], which as
  * the Block of this Solver it does not have: the epigraph Variable, which
  * the cuts keep in the scale of the value functions, are given that
  * weight in turn, so that the master is the problem times it, and its
  * bound is divided by it [see solve_MILP_master()]. */

 LinearFunction::v_coeff_pair cp;
 cp.reserve( neta );
 const double wB = f_Block->get_objective_weight();
 for( auto & eta : *v_eta )
  cp.emplace_back( & eta , wB );

 auto obj = new FRealObjective( f_master ,
                                new LinearFunction( std::move( cp ) ) );
 obj->set_sense( Objective::eMin , eNoMod );
 f_master->set_objective( obj , eNoMod );

 // the master disposes of the two lists, as an AbstractBlock deletes only
 // the containers it is told how to [see BaseGroup::set_storage_deleter()];
 // its Objective and the epigraph Variable are deleted in dismantle()
 auto cuts = new std::list< FRowConstraint >;
 v_cuts = cuts;
 f_master->add_dynamic_constraint( *cuts , "cuts" );
 f_master->get_dynamic_constraint_groups().back()->set_storage_deleter(
					   [ cuts ]( void ) { delete cuts; } );

 // the trust region, if any, is filled at the start of each cut loop
 auto trust = new std::list< FRowConstraint >;
 v_trust = trust;
 f_master->add_dynamic_constraint( *trust , "trust" );
 f_master->get_dynamic_constraint_groups().back()->set_storage_deleter(
					 [ trust ]( void ) { delete trust; } );

 }  // end( BendersDecompositionSolver::build_MILP_master )

/*--------------------------------------------------------------------------*/

int BendersDecompositionSolver::solve_MILP_master( void )
{
 static const std::string _prfx =
                        "BendersDecompositionSolver::solve_MILP_master: ";

 const Index nx = v_x.size();
 const Index K = v_BF.size();
 /* How much a cut has to be violated to be worth adding (dblCutTol),
  * relative to the value of the cut at the incumbent: an absolute threshold
  * would be below the noise of the master on an instance whose values are
  * large, and the loop would keep separating cuts that say nothing. It is
  * also what the gap of the loop can be closed to, and a master Solver
  * that holds the cuts more tightly than its default can take a smaller
  * one. */

 const double tol = f_cut_tol;

 auto violated = [ tol ]( double f , double eta ) {
  return( f - eta > tol * std::max( 1.0 , std::abs( f ) ) );
  };

 /* Whether a cut is violated is measured by its value at the incumbent,
  * not by the value of the function it cuts: the two are the same when the
  * subproblem is solved exactly, but a Solver that is not exact, e.g., a
  * Lagrangian dual, gives a value that is an upper estimate and a cut that
  * touches its lower one, and a cut measured by the former would be found
  * violated again at the same incumbent, forever. */

 auto at_x = [ & ]( const std::vector< double > & g , double alpha ) {
  for( Index i = 0 ; i < nx ; ++i )
   alpha += g[ i ] * v_x[ i ]->get_value();
  return( alpha );
  };

 /* When no cut is violated, the master value is a lower bound and the value
  * functions at the incumbent give an upper one: the two differ only by how
  * much each value is above its epigraph Variable, which a Solver that is
  * not exact leaves. The upper bound is recorded, and a gap beyond
  * dblRelAcc is declared by kLowPrecision rather than hidden by kOK. */

 auto finish = [ & ]( double excess ) {
  f_solved = true;
  f_ub = f_value + std::max( excess , 0.0 );
  if( f_ub - f_value > f_rel_acc * std::max( 1.0 , std::abs( f_value ) ) )
   return( int( kLowPrecision ) );
  return( int( kOK ) );
  };

 /* A cut is a Constraint on the master, i.e., eta - g x >= alpha for an
  * optimality one and - g x >= alpha for a feasibility one, the latter
  * having no epigraph Variable since it cuts away an x for which the
  * subproblem has no solution at all. */

 auto add_cut = [ & ]( ColVariable * eta ,
                       const std::vector< double > & g , double alpha ,
                       bool scalable = true ) {
  /* A feasibility cut is a ray, hence its scale is arbitrary and putting all
   * of them on the same one is up to whoever generates them [see
   * feasibility_cut_norm_type]; a combinatorial one is not a ray, and its
   * coefficients mean what they say. */

  double scale = 1;
  if( scalable && ( ! eta ) && ( f_cut_norm != eNoNorm ) ) {
   double nrm = 0;
   for( Index i = 0 ; i < nx ; ++i )
    switch( f_cut_norm ) {
     case( eOneNorm ): nrm += std::abs( g[ i ] ); break;
     case( eTwoNorm ): nrm += g[ i ] * g[ i ]; break;
     default:          nrm = std::max( nrm , std::abs( g[ i ] ) );
     }

   if( f_cut_norm == eTwoNorm )
    nrm = std::sqrt( nrm );

   if( nrm > 0 )
    scale = 1 / nrm;
   }

  LinearFunction::v_coeff_pair cp;
  cp.reserve( nx + 1 );

  if( eta )
   cp.emplace_back( eta , 1 );

  for( Index i = 0 ; i < nx ; ++i )
   if( g[ i ] )
    cp.emplace_back( v_x[ i ] , - g[ i ] * scale );

  std::list< FRowConstraint > nc( 1 );
  nc.front().set_function( new LinearFunction( std::move( cp ) ) );
  nc.front().set_lhs( alpha * scale );
  nc.front().set_rhs( Inf< double >() );

  /* The Modification has to reach the master Solver, which is in the middle
   * of the loop this cut is generated by: it has to see the new Constraint
   * before it is asked to solve again. */

  f_master->add_dynamic_constraints( *v_cuts , nc , eModBlck );
  ++f_cuts;
  };

 /* The unified cut is a cut in ( x , eta ): the separation problem is the
  * phase one with the epigraph inequality among the rows that carry a slack
  * [see unified_cut_type], its value is zero exactly at the points of the
  * epigraph of the value function, and its linearization there, asked to be
  * nonpositive, is the cut. Its scale is arbitrary, the cut being homogeneous
  * in the multipliers, hence it is scaled like a feasibility one. */

 auto add_unified_cut = [ & ]( ColVariable * eta ,
                               const std::vector< double > & g ,
                               double alpha ) {
  double scale = 1;
  if( f_cut_norm != eNoNorm ) {
   double nrm = 0;
   for( Index i = 0 ; i <= nx ; ++i )
    switch( f_cut_norm ) {
     case( eOneNorm ): nrm += std::abs( g[ i ] ); break;
     case( eTwoNorm ): nrm += g[ i ] * g[ i ]; break;
     default:          nrm = std::max( nrm , std::abs( g[ i ] ) );
     }

   if( f_cut_norm == eTwoNorm )
    nrm = std::sqrt( nrm );

   if( nrm > 0 )
    scale = 1 / nrm;
   }

  LinearFunction::v_coeff_pair cp;
  cp.reserve( nx + 1 );

  if( g[ nx ] )
   cp.emplace_back( eta , - g[ nx ] * scale );

  for( Index i = 0 ; i < nx ; ++i )
   if( g[ i ] )
    cp.emplace_back( v_x[ i ] , - g[ i ] * scale );

  std::list< FRowConstraint > nc( 1 );
  nc.front().set_function( new LinearFunction( std::move( cp ) ) );
  nc.front().set_lhs( alpha * scale );
  nc.front().set_rhs( Inf< double >() );

  f_master->add_dynamic_constraints( *v_cuts , nc , eModBlck );
  ++f_cuts;
  };

 /* One round of separation of the unified cuts: it returns how many have been
  * added, zero saying that the incumbent is in the epigraph of every value
  * function and the master is therefore the problem.
  *
  * With at_core the separation is done at the core point instead, which is
  * the Pareto-optimal cut of Papadakos read for a cut that carries the
  * epigraph Variable too [see cut_strengthening_type]: the separation
  * problem of a unified cut has, on the instances measured, an optimal face
  * with more than one vertex, so which supporting half-space comes out
  * depends on the algorithm that solves it, and separating at an interior
  * point is what chooses among them. The cut is added whether or not it is
  * violated, it being generated at a point that has nothing to do with the
  * incumbent.
  *
  * With perturbed the separation is done instead at the incumbent moved by
  * dbl_BDSlv_ParetoMu towards the core point, which is the cut of Sherali
  * and Lunday: one problem per subproblem as without it, whose optimal face
  * the step reduces to one of the vertices that are optimal at the
  * incumbent. Being generated elsewhere, the cut is added when it is
  * violated at the incumbent, which is computed from its coefficients. */

 auto separate_unified = [ & ]( int & status , bool at_core = false ,
                                bool perturbed = false ) -> Index {
  Index added = 0;

  std::vector< double > x_inc;
  std::vector< double > eta_inc;
  const bool moved = at_core || perturbed;

  if( moved ) {
   const double mu = at_core ? 1 : f_pareto_mu;
   x_inc.resize( nx );
   eta_inc.resize( K );
   for( Index i = 0 ; i < nx ; ++i ) {
    x_inc[ i ] = v_x[ i ]->get_value();
    v_x[ i ]->set_value( x_inc[ i ] + mu * ( v_core[ i ] - x_inc[ i ] ) );
    }
   for( Index k = 0 ; k < K ; ++k ) {
    eta_inc[ k ] = (*v_eta)[ k ].get_value();
    (*v_eta)[ k ].set_value( eta_inc[ k ] +
                             mu * ( v_core_eta[ k ] - eta_inc[ k ] ) );
    }
   }

  for( Index k = 0 ; k < K ; ++k ) {
   auto bf = v_BF1[ k ];

   /* An empty separation problem is an answer and not a failure for the
    * normalizations that do not give every row something of its own to be
    * relaxed by: with the deepest one, what it says is that no displacement
    * of ( x , eta ) makes the subproblem consistent, and with the single
    * slack that the violated row is one the slack does not reach. Either
    * way, no subproblem is feasible for any x, hence (B) is not, and the
    * status travels up as it comes. */

   sub_time_limit( bf , v_BF1_max_time[ k ] );
   const int st = bf->compute();
   if( ( st != kOK ) && ( st != kLowPrecision ) ) {
    status = st;
    return( added );
    }

   if( ! bf->has_linearization( true ) )
    if( ! bf->compute_new_linearization( true ) )
     throw( std::logic_error( _prfx + "no linearization of the separation "
                              "problem of subproblem " +
                              std::to_string( k ) ) );

   double viol = bf->get_value();
   if( ( ! moved ) && ( viol <= 0 ) )   // the incumbent is in the epigraph
    continue;

   std::vector< double > g( nx + 1 , 0 );
   bf->get_linearization_coefficients( g.data() , Range( 0 , nx + 1 ) );

   // a cut generated at the perturbed incumbent is judged at the incumbent
   if( perturbed ) {
    viol = bf->get_linearization_constant() + g[ nx ] * eta_inc[ k ];
    for( Index i = 0 ; i < nx ; ++i )
     viol += g[ i ] * x_inc[ i ];
    if( viol <= 0 )
     continue;
    }

   /* How much the cut is violated is not the value of the separation
    * problem: that value is scaled by the multipliers, which the costs of
    * the slacks bound [see unified_cut_type], hence dividing it by the
    * coefficient the cut gives the epigraph Variable, or by the largest of
    * the others when that is zero, is what puts the violation back into the
    * units of the master and makes the test independent of those costs. */

   double cs = std::abs( g[ nx ] );
   double xs = std::abs( perturbed ? eta_inc[ k ]
                                   : (*v_eta)[ k ].get_value() );

   if( cs == 0 )
    for( Index i = 0 ; i < nx ; ++i ) {
     cs = std::max( cs , std::abs( g[ i ] ) );
     xs = std::max( xs , std::abs( perturbed ? x_inc[ i ]
                                             : v_x[ i ]->get_value() ) );
     }

   if( ( ! at_core ) &&
       ( ( cs == 0 ) || ( viol <= tol * cs * std::max( 1.0 , xs ) ) ) )
    continue;

   add_unified_cut( & (*v_eta)[ k ] , g , bf->get_linearization_constant() );
   ++added;
   }

  /* The core point is then moved towards the incumbent, so that it keeps
   * track of where the master is going, and the incumbent is put back where
   * the master solver left it. */

  if( moved ) {
   for( Index i = 0 ; i < nx ; ++i ) {
    v_core[ i ] += f_core_move * ( x_inc[ i ] - v_core[ i ] );
    v_x[ i ]->set_value( x_inc[ i ] );
    }
   for( Index k = 0 ; k < K ; ++k ) {
    v_core_eta[ k ] += f_core_move * ( eta_inc[ k ] - v_core_eta[ k ] );
    (*v_eta)[ k ].set_value( eta_inc[ k ] );
    }
   }

  return( added );
  };

 /* Cutting away an x at which a subproblem has no solution: which cut that is
  * is a parameter [see feasibility_cut_type]. The no-good one forbids the
  * current assignment and nothing else, hence it is written out of the
  * incumbent rather than out of any certificate, by the BendersBFunction as
  * in the convex regime [see BendersBFunction::intNoGood]. */

 /* An infeasible subproblem whose Solver gives no certificate, when one is
  * needed, cannot be cut away. */

 auto no_certificate = [ & ]( Index k ) {
  throw( std::logic_error( _prfx + "subproblem " + std::to_string( k ) +
                           " is infeasible and its Solver gives no "
                           "unbounded dual direction, hence no feasibility "
                           "cut can be generated: switch the presolve of "
                           "the subproblem Solver off, it detecting the "
                           "infeasibility on the reduced problem and "
                           "leaving no certificate for the original one" ) );
  };

 auto add_feasibility_cut = [ & ]( Index kk , const std::vector< double > & g ,
                                   double alpha , bool check = true ) {
  if( f_feas_cut == eAlwaysFeasible )
   throw( std::logic_error( _prfx + "a subproblem is infeasible while "
                            "int_BDSlv_FeasCut says none can be" ) );

  if( f_feas_cut == eFarkas ) {
   add_cut( nullptr , g , alpha );
   return;
   }

  if( f_feas_cut == ePhaseOne ) {
   /* The cut is the linearization of the least violation, asked to be
    * nonpositive. The phase one is a relaxation of the subproblem whenever
    * something of it could not be replicated, so the cut may fail to cut the
    * incumbent: the certificate, which never fails to, is asked for then. */

   auto bf = v_BF1[ kk ];
   std::vector< double > g1( nx , 0 );
   double alpha1 = 0;

   if( bf )
    sub_time_limit( bf , v_BF1_max_time[ kk ] );

   if( bf && ( bf->compute() == kOK ) &&
       ( bf->has_linearization( true ) ||
         bf->compute_new_linearization( true ) ) ) {
    bf->get_linearization_coefficients( g1.data() , Range( 0 , nx ) );
    alpha1 = bf->get_linearization_constant();

    double viol = alpha1;
    for( Index i = 0 ; i < nx ; ++i )
     viol += g1[ i ] * v_x[ i ]->get_value();

    if( ( ! check ) || ( viol > tol ) ) {   // it does cut the incumbent
     add_cut( nullptr , g1 , alpha1 , false );
     return;
     }
    }

   // the certificate is there only if the Solver of the subproblem gives
   // one [see get_cut()]
   if( g.empty() )
    no_certificate( kk );
   add_cut( nullptr , g , alpha );
   return;
   }

  auto bf = v_BF[ kk ];
  if( ! bf->has_linearization( false ) )
   throw( std::logic_error( _prfx + "subproblem " + std::to_string( kk ) +
                            " is infeasible and gives no no-good cut" ) );

  std::vector< double > ng( nx );
  bf->get_linearization_coefficients( ng.data() , Range( 0 , nx ) );
  add_cut( nullptr , ng , bf->get_linearization_constant() , false );
  };

 /* Evaluating one value function at the point the x currently hold, and
  * reading the cut out of it: the linearization is the cut, a diagonal one
  * when the subproblem is feasible and a vertical one, i.e., the Farkas
  * certificate, when it is not. */

 auto get_cut = [ & ]( Index k , std::vector< double > & g , double & alpha ,
                       bool & diagonal , bool & cut ) {
  auto bf = v_BF[ k ];

  sub_time_limit( bf , v_BF_max_time[ k ] );
  const int st = bf->compute();

  /* A subproblem stopped by its limits of time or iterations may have no
   * upper bound, which is the value its cut is written with, hence it gives
   * no cut in this round, and the round is kLowPrecision: if no other cut is
   * violated the loop ends, and the upper bound is that of the recovery
   * [see recover_upper_bound()]. */

  cut = ( st != kStopTime ) && ( st != kStopIter );
  if( ! cut )
   return( int( kLowPrecision ) );

  // a subproblem solved to less than the accuracy asked is taken, as the
  // master is, and its kLowPrecision is passed on [see below]
  if( ( st != kOK ) && ( st != kLowPrecision ) && ( st != kInfeasible ) )
   return( st );

  diagonal = ( st != kInfeasible );

  /* An infeasible subproblem that is cut away by forbidding the assignment
   * needs no certificate, and asking for one would throw; the phase one does
   * ask for it, the certificate being what it falls back on. */

  if( ( ! diagonal ) && ( f_feas_cut == eCombinatorial ) )
   return( int( kOK ) );

  if( ! bf->has_linearization( diagonal ) )
   if( ! bf->compute_new_linearization( diagonal ) ) {
    if( diagonal )
     throw( std::logic_error( _prfx + "no linearization of subproblem " +
                              std::to_string( k ) ) );

    // the phase one needs no certificate unless its cut does not cut the
    // incumbent, which is when its absence is an error [see
    // add_feasibility_cut()]: an empty g says it is not there
    if( f_feas_cut == ePhaseOne ) {
     g.clear();
     return( int( kOK ) );
     }
    no_certificate( k );
    }

  bf->get_linearization_coefficients( g.data() , Range( 0 , nx ) );
  alpha = bf->get_linearization_constant();
  return( ( st == kLowPrecision ) ? int( kLowPrecision ) : int( kOK ) );
  };

 /* Every value function of a round is evaluated at the same point, and the
  * evaluation of one touches nothing but its own sub-Block, its Solver and
  * its BendersBFunction: the Modification that write the point into the
  * sub-Block stop at the BendersBFunction, which ignores them, and the x are
  * only read. Hence the K evaluations can run in f_max_thread threads, each
  * writing into its own slot of v_eval, and the cuts are then added one by
  * one in the order of k, so that the master sees exactly what it sees when
  * they are evaluated one after the other. */

 struct Evaluation {
  int status;             ///< what get_cut() returned
  std::vector< double > g;  ///< the coefficients of the cut
  double alpha;           ///< its constant
  bool diagonal;          ///< true for an optimality cut
  bool cut;               ///< false if the subproblem gives no cut
  };

 std::vector< Evaluation > v_eval( K );

 auto evaluate_all = [ & ]( void ) {
  parallel_for( K , max_thread( f_max_thread ) , [ & ]( std::size_t k ) {
                 auto & e = v_eval[ k ];
                 e.g.assign( nx , 0 );
                 e.status = get_cut( k , e.g , e.alpha , e.diagonal ,
                                     e.cut ); } );
  };

 /* The Pareto-optimal cuts of Papadakos: the very same evaluation, but at the
  * core point rather than at the incumbent, hence one more cut per subproblem
  * and per round. The cut is added whether or not it is violated, it being
  * generated at a point that has nothing to do with the incumbent, and the
  * core point is then moved towards the incumbent so that it keeps track of
  * where the master is going [see cut_strengthening_type]. */

 auto add_pareto_cuts = [ & ]( void ) {
  std::vector< double > x_inc( nx );
  for( Index i = 0 ; i < nx ; ++i ) {
   x_inc[ i ] = v_x[ i ]->get_value();
   v_x[ i ]->set_value( v_core[ i ] );
   }

  std::vector< double > gs( nx , 0 );
  double as = 0;
  bool all_feasible = true;

  evaluate_all();

  for( Index k = 0 ; k < K ; ++k ) {
   auto & g = v_eval[ k ].g;
   const double alpha = v_eval[ k ].alpha;
   const bool diagonal = v_eval[ k ].diagonal;
   if( ( v_eval[ k ].status != kOK ) &&
       ( v_eval[ k ].status != kLowPrecision ) )
    break;

   if( ! v_eval[ k ].cut ) {   // nor is a cut aggregated without it
    all_feasible = false;
    continue;
    }

   /* The core point is not the incumbent, hence a no-good cut written out of
    * it would forbid an assignment that has nothing to do with the one being
    * looked at, and would not even be valid: only the certificate, which is a
    * cut of the value function itself, can be taken here. */

   if( ! diagonal ) {   // a feasibility cut is never aggregated
    all_feasible = false;
    if( ( f_feas_cut == eFarkas ) || ( f_feas_cut == ePhaseOne ) )
     add_feasibility_cut( k , g , alpha , false );
    continue;
    }

   if( f_cut_type == eSingleCut ) {
    for( Index i = 0 ; i < nx ; ++i )
     gs[ i ] += g[ i ];
    as += alpha;
    continue;
    }

   add_cut( & (*v_eta)[ k ] , g , alpha );
   }

  if( ( f_cut_type == eSingleCut ) && all_feasible )
   add_cut( & (*v_eta)[ 0 ] , gs , as );

  for( Index i = 0 ; i < nx ; ++i ) {
   v_core[ i ] += f_core_move * ( x_inc[ i ] - v_core[ i ] );
   v_x[ i ]->set_value( x_inc[ i ] );
   }
  };

 /* The core point starts wherever the x are when the loop does, which is
  * where whoever built the model left them: a point in the relative interior
  * of the master feasible set is what the theory asks for. */

 f_cuts = 0;
 f_rounds = 0;

 if( ( f_pareto == ePapadakos ) || ( f_pareto == eSheraliLunday ) ) {
  v_core.resize( nx );
  for( Index i = 0 ; i < nx ; ++i )
   v_core[ i ] = v_x[ i ]->get_value();

  // the core point of a unified cut has an epigraph component too, the cut
  // being a cut in ( x , eta )
  if( f_unified != eNoUnified )
   v_core_eta.assign( v_eta->size() , 0 );
  }

 int status = kOK;

 // whether some subproblem of the last round has been solved to less than
 // the accuracy asked, in which case the result is at most kLowPrecision
 bool lowp = false;

 /* One line of log per round, if a log is attached: the lower bound of the
  * master, the best upper bound found so far, the cuts added in the round
  * (and in all) and the time. The upper bound of a round is the value of
  * the incumbent of the master (above its lower bound in a MILP stopped
  * with a gap) plus how much the value functions are above their epigraph
  * Variable at the incumbent, which is the value of the incumbent only when
  * every subproblem has one, i.e., when none has given a feasibility cut. */

 double best_ub = Inf< double >();
 double inc_value = Inf< double >();

 // the value of the master, which is a lower bound only without the box of
 // the trust region [see inc_value for that of its incumbent]
 double mval = - Inf< double >();

 // whether the box of the trust region is in the master, and its radius
 bool tr_on = false;
 double tr_delta = f_tr_radius;

 // the excess of the value functions over their epigraph Variable is in
 // the scale of the problem, as mval and inc_value are, the master being the
 // problem times the weight of (B) [see build_MILP_master()]

 /* The solution of the round of best_ub, kept to be put back if the loop
  * stops on the gap rather than at the last incumbent [see close_at_best],
  * where it becomes v_best_sol: the Variable of (B) the master holds, as
  * get_var_solution() reads them, the x and the epigraph Variable. */

 std::vector< std::pair< ColVariable * , double > > best_sol;

 auto keep_best = [ & ]( void ) {
  best_sol.clear();
  auto keep = [ & ]( ColVariable & v ) {
   best_sol.emplace_back( & v , v.get_value() );
   };
  auto vars = [ & ]( const Block * blk , auto & self , bool down ) -> void {
   blk->for_each_variable_group( [ & ]( const BaseGroup & group ) {
     for_each_as_any_of< ColVariable >( group , keep ); } );
   if( down )
    for( Index i = 0 ; i < blk->get_number_nested_Blocks() ; ++i )
     self( blk->get_nested_Block( i ) , self , true );
   };
  vars( f_Block , vars , false );
  for( auto k : v_master_block )
   vars( f_Block->get_nested_Block( k ) , vars , true );
  for( auto x : v_x )
   keep( *x );
  for( auto & eta : *v_eta )
   keep( eta );
  };

 auto log_round = [ & ]( Index added , bool feasible , double excess ) {
  if( feasible && ( inc_value + std::max( excess , 0.0 ) < best_ub ) ) {
   best_ub = inc_value + std::max( excess , 0.0 );
   keep_best();
   }
  if( ! f_log )
   return;
  const auto prec = f_log->precision();
  *f_log << "BendersDecompositionSolver: round " << f_rounds
	 << std::setprecision( 12 ) << ", lb " << f_value << ", ub ";
  if( best_ub < Inf< double >() )
   *f_log << best_ub;
  else
   *f_log << "inf";
  *f_log << ", cuts " << added << " (" << f_cuts << ")";
  if( tr_on )
   *f_log << ", box " << tr_delta;
  *f_log
	 << std::setprecision( 3 ) << ", " << get_elapsed_time() << " s"
	 << std::setprecision( prec ) << std::endl;
  };

 /* A cut is violated by more than tol at an incumbent where the master,
  * which has it already, only satisfies it up to its own tolerances: added
  * once more, it gives back the same incumbent, and the loop would go on
  * forever. Hence, when the master gives back the incumbent of the last
  * round, no optimality cut is added again and the round is the last one,
  * with the gap that finish() finds. */

 std::vector< double > last_x , last_eta;

 auto same_incumbent = [ & ]() {
  std::vector< double > x( nx ) , eta( v_eta->size() );
  for( Index i = 0 ; i < nx ; ++i )
   x[ i ] = v_x[ i ]->get_value();
  for( Index k = 0 ; k < eta.size() ; ++k )
   eta[ k ] = (*v_eta)[ k ].get_value();
  const bool same = ( x == last_x ) && ( eta == last_eta );
  last_x = std::move( x );
  last_eta = std::move( eta );
  return( same );
  };

 /* The trust region [see dblTRRadius] is the box | x_i - c_i | <=
  * delta around a center c, made of rows of the master, since the bounds of
  * the x belong to (B). The center starts where the x are when the loop
  * does, and moves to the incumbent x when this is a serious step, i.e.,
  * when its value f( x ) is below that of the center by at least a fraction
  * tr_m of the decrease that the master predicts; delta doubles when the box
  * is binding at the incumbent of a serious step, and it never shrinks.
  * When no cut is violated, the model is exact at the incumbent: if the box
  * is not binding there, or the step is not a serious one, the box is taken
  * away and the loop goes on as without it, so that the master value it
  * stops with is a lower bound, whatever the x. */

 const double tr_m = 0.1;
 double tr_fc = Inf< double >();   // the value of the center
 std::vector< double > tr_c;

 auto tr_drop = [ & ]( void ) {
  if( ! tr_on )
   return;
  f_master->remove_dynamic_constraints( *v_trust ,
                                        Range( 0 , v_trust->size() ) ,
                                        eModBlck );
  tr_on = false;
  };

 auto tr_move = [ & ]( void ) {
  auto row = v_trust->begin();
  for( Index i = 0 ; i < nx ; ++i , ++row ) {
   const double lo = tr_c[ i ] - tr_delta;
   const double hi = tr_c[ i ] + tr_delta;
   // the box never empty in between, for whoever reads it in the middle
   if( lo > row->get_rhs() ) {
    row->set_rhs( hi , eModBlck );
    row->set_lhs( lo , eModBlck );
    }
   else {
    row->set_lhs( lo , eModBlck );
    row->set_rhs( hi , eModBlck );
    }
   }
  };

 /* What the trust region does at the end of a round, given the cuts added
  * in it, whether every subproblem is feasible at the incumbent and how
  * much the value functions are above their epigraph Variable there: true
  * if the loop has to go on whether or not cuts have been added. */

 auto tr_update = [ & ]( Index added , bool feasible , double excess ) {
  bool binding = false;
  for( Index i = 0 ; i < nx ; ++i )
   if( std::abs( v_x[ i ]->get_value() - tr_c[ i ] ) >=
       tr_delta * ( 1 - 1e-9 ) ) {
    binding = true;
    break;
    }

  bool serious = false;
  if( feasible ) {
   const double fx = inc_value + std::max( excess , 0.0 );
   serious = ( tr_fc == Inf< double >() ) ||
             ( fx <= tr_fc - tr_m * ( tr_fc - mval ) );
   if( serious ) {
    for( Index i = 0 ; i < nx ; ++i )
     tr_c[ i ] = v_x[ i ]->get_value();
    tr_fc = fx;
    if( binding )
     tr_delta *= 2;
    }
   }

  if( added ) {
   if( serious )
    tr_move();
   return( false );
   }

  if( serious && binding )
   tr_move();
  else
   tr_drop();
  return( true );
  };

 /* The master value is a lower bound and best_ub an upper one: when they
  * are within dblRelAcc, the problem is solved, whether or not a cut is
  * violated at the incumbent, which may be another optimum of the master
  * where the model is not exact yet, and a master with an optimal face of
  * more than one point can give such incumbents for many rounds. The
  * solution goes back to that of best_ub, where the value functions are
  * evaluated once more to leave there the y^k, and the epigraph Variable
  * take their values, which is what recover_upper_bound() reads the cost
  * of the design from. It is asked only in a round that adds cuts, one
  * that adds none being the last one anyway [see finish]. Returns true if
  * the loop has to stop. */

 auto close_at_best = [ & ]( int & ret ) {
  if( tr_on || ( best_ub == Inf< double >() ) ||
      ( best_ub - f_value >
	f_rel_acc * std::max( 1.0 , std::abs( f_value ) ) ) )
   return( false );

  for( auto & [ v , val ] : best_sol )
   v->set_value( val );
  evaluate_all();

  double fs = 0;
  for( Index k = 0 ; k < K ; ++k ) {
   const int st = v_eval[ k ].status;
   if( ( st != kOK ) && ( st != kLowPrecision ) ) {
    ret = st;
    return( true );
    }
   lowp |= ( st == kLowPrecision );
   if( f_cut_type == eSingleCut )
    fs += v_BF[ k ]->get_value();
   else
    (*v_eta)[ k ].set_value( v_BF[ k ]->get_value() );
   }
  if( f_cut_type == eSingleCut )
   (*v_eta)[ 0 ].set_value( fs );
  keep_best();
  v_best_sol = std::move( best_sol );

  f_solved = true;
  f_ub = best_ub;
  ret = ( status != kOK ) ? status : lowp ? int( kLowPrecision )
                                          : int( kOK );
  return( true );
  };

 // a box left by a previous call, which has stopped with it, goes away
 if( ! v_trust->empty() )
  f_master->remove_dynamic_constraints( *v_trust ,
                                        Range( 0 , v_trust->size() ) ,
                                        eModBlck );

 if( ( f_tr_radius > 0 ) && nx ) {
  tr_c.resize( nx );
  std::list< FRowConstraint > nr( nx );
  auto row = nr.begin();
  for( Index i = 0 ; i < nx ; ++i , ++row ) {
   tr_c[ i ] = v_x[ i ]->get_value();
   LinearFunction::v_coeff_pair cp( { { v_x[ i ] , 1 } } );
   row->set_function( new LinearFunction( std::move( cp ) ) );
   row->set_lhs( tr_c[ i ] - tr_delta );
   row->set_rhs( tr_c[ i ] + tr_delta );
   }
  f_master->add_dynamic_constraints( *v_trust , nr , eModBlck );
  tr_on = true;

  /* The value functions at the center give the first cuts, those where the
   * master is going to look first, and their sum with the Objective of (B)
   * the value of the center, which the first serious step has to improve
   * upon; a center where some subproblem has no solution only gives its
   * feasibility cut, and the first master point becomes the center. */

  evaluate_all();
  bool cfeas = true;
  double fc = 0;
  for( Index k = 0 ; k < K ; ++k ) {
   const int st = v_eval[ k ].status;
   if( ( st != kOK ) && ( st != kLowPrecision ) )
    return( st );
   if( ! v_eval[ k ].cut ) {   // the center has no value then
    cfeas = false;
    continue;
    }
   if( ! v_eval[ k ].diagonal ) {
    add_feasibility_cut( k , v_eval[ k ].g , v_eval[ k ].alpha );
    cfeas = false;
    continue;
    }
   fc += v_BF[ k ]->get_value();
   if( f_cut_type != eSingleCut )
    add_cut( & (*v_eta)[ k ] , v_eval[ k ].g , v_eval[ k ].alpha );
   }
  auto ob = dynamic_cast< RealObjective * >( f_Block->get_objective() );
  if( cfeas && ob ) {
   ob->compute();
   tr_fc = ob->value() + fc;
   }
  }

 for( int round = 0 ; round < f_max_rounds ; ++round ) {

  lowp = false;

  ++f_rounds;

  // the time is checked at each round, and what is left of it is all the
  // master can take
  if( get_elapsed_time() >= f_max_time )
   return( kStopTime );
  master_time_limit();

  status = f_master_solver->compute( round > 0 );

  // a box that leaves out all the master is taken away, and the master
  // solved again without it
  if( tr_on && ( status == kInfeasible ) ) {
   tr_drop();
   continue;
   }

  if( ( status != kOK ) && ( status != kLowPrecision ) )
   return( status );

  f_master_solver->get_var_solution();

  // the MILP master is the problem times the weight of (B) [see
  // build_MILP_master()]
  mval = f_master_solver->get_lb() / f_Block->get_objective_weight();
  inc_value = f_master_solver->get_ub() / f_Block->get_objective_weight();
  if( inc_value == Inf< double >() )
   inc_value = mval;
  f_value = tr_on ? - Inf< double >() : mval;

  const bool stalled = same_incumbent();

  /* The unified cuts are separated on their own: one problem per subproblem,
   * telling feasibility and optimality apart by itself, hence neither the
   * feasibility cuts nor the aggregation have anything to do here. The
   * Pareto ones do: the separation problem of a unified cut has an optimal
   * face with more than one vertex, and a round at the core point is what
   * chooses among them. */

  if( f_unified != eNoUnified ) {
   int st = kOK;
   Index added = separate_unified( st , false ,
                                   f_pareto == eSheraliLunday );

   if( ( st != kOK ) && ( st != kLowPrecision ) )
    return( st );

   if( f_pareto == ePapadakos ) {
    added += separate_unified( st , true );

    if( ( st != kOK ) && ( st != kLowPrecision ) )
     return( st );
    }

   if( added && ( ! stalled ) ) {
    int ret;
    if( close_at_best( ret ) )
     return( ret );
    continue;
    }

   /* The separation problems say that the incumbent is in the epigraph of
    * every value function, but they say it through multipliers that the
    * costs of the slacks bound, hence a cut can be missed when those costs
    * are far from the scale of the model. What closes the loop is therefore
    * the value functions themselves, evaluated here, which is also what
    * leaves the y^k where map_back_solution() reads them from: if one of
    * them is above its epigraph Variable after all, its ordinary cut is
    * added and the loop goes on. */

   Index late = 0;
   double excess = 0;   // how much the values are above the epigraph
   bool feasible = true;

   evaluate_all();

   for( Index k = 0 ; k < K ; ++k ) {
    auto & g = v_eval[ k ].g;
    const double alpha = v_eval[ k ].alpha;
    const bool diagonal = v_eval[ k ].diagonal;

    const int st = v_eval[ k ].status;
    if( ( st != kOK ) && ( st != kLowPrecision ) )
     return( st );
    lowp |= ( st == kLowPrecision );
    if( ! v_eval[ k ].cut )
     continue;

    if( ! diagonal ) {
     add_feasibility_cut( k , g , alpha );
     ++late;
     feasible = false;
     continue;
     }

    const double eta = (*v_eta)[ k ].get_value();
    excess += v_BF[ k ]->get_value() - eta;
    if( ( ! stalled ) && violated( at_x( g , alpha ) , eta ) ) {
     add_cut( & (*v_eta)[ k ] , g , alpha );
     ++late;
     }
    }

   log_round( late , feasible , excess );

   if( tr_on && tr_update( late , feasible , excess ) )
    continue;

   if( late ) {
    int ret;
    if( close_at_best( ret ) )
     return( ret );
    continue;
    }

   const int cl = finish( excess );
   return( ( status != kOK ) ? status : lowp ? int( kLowPrecision ) : cl );
   }

  // evaluate each value function at the master solution- - - - - - - - - - -

  std::vector< double > gs( nx , 0 );   // the aggregated linearization
  double as = 0;
  double fs = 0;
  double excess = 0;   // how much the values are above the epigraph
  bool all_feasible = true;
  Index added = 0;

  evaluate_all();

  for( Index k = 0 ; k < K ; ++k ) {
   auto & g = v_eval[ k ].g;
   const double alpha = v_eval[ k ].alpha;
   const bool diagonal = v_eval[ k ].diagonal;

   const int st = v_eval[ k ].status;
   if( ( st != kOK ) && ( st != kLowPrecision ) )
    return( st );
   lowp |= ( st == kLowPrecision );

   if( ! v_eval[ k ].cut ) {   // nor is a cut aggregated without it
    all_feasible = false;
    continue;
    }

   if( ! diagonal ) {   // a feasibility cut is never aggregated
    all_feasible = false;
    add_feasibility_cut( k , g , alpha );
    ++added;
    continue;
    }

   const double fk = v_BF[ k ]->get_value();

   if( f_cut_type == eSingleCut ) {
    for( Index i = 0 ; i < nx ; ++i )
     gs[ i ] += g[ i ];
    as += alpha;
    fs += fk;
    continue;
    }

   // the cut is violated only if the epigraph Variable is below the cut
   const double eta = (*v_eta)[ k ].get_value();
   excess += fk - eta;
   if( ( ! stalled ) && violated( at_x( g , alpha ) , eta ) ) {
    add_cut( & (*v_eta)[ k ] , g , alpha );
    ++added;
    }
   }

  /* The aggregated cut is a valid one only if every subproblem has a value
   * to contribute to it, i.e., if none of them is infeasible. */

  if( ( f_cut_type == eSingleCut ) && all_feasible ) {
   const double eta = (*v_eta)[ 0 ].get_value();
   excess = fs - eta;
   if( ( ! stalled ) && violated( at_x( gs , as ) , eta ) ) {
    add_cut( & (*v_eta)[ 0 ] , gs , as );
    ++added;
    }
   }

  log_round( added , all_feasible , excess );

  if( tr_on && tr_update( added , all_feasible , excess ) )
   continue;

  if( ! added ) {   // no cut is violated: the master is the problem
   const int cl = finish( excess );
   return( ( status != kOK ) ? status : lowp ? int( kLowPrecision ) : cl );
   }

  int ret;
  if( close_at_best( ret ) )
   return( ret );

  /* The Pareto-optimal cuts come after the ordinary ones, and only when
   * those exist: a round that adds none is the last one, and the value
   * functions have to be left evaluated at the incumbent, which is where
   * map_back_solution() reads the y^k of each subproblem from. */

  if( f_pareto == ePapadakos )
   add_pareto_cuts();
  }

 return( kStopIter );

 }  // end( BendersDecompositionSolver::solve_MILP_master )

/*--------------------------------------------------------------------------*/

int BendersDecompositionSolver::recover_upper_bound( void )
{
 static const std::string _prfx =
                    "BendersDecompositionSolver::recover_upper_bound: ";

 /* The cost of the design. In the MILP regime it is the value of the master
  * without that of the epigraph Variable; in the convex regime the design is
  * the best point of the bundle, which the master Solver writes into the x,
  * and it is the value there without that of the value functions, which
  * each subproblem gives again at that point below. */

 const bool milp = ( f_regime == eMILPMaster );
 double ub;
 if( milp ) {
  ub = f_value;
  for( const auto & eta : *v_eta )
   ub -= eta.get_value();
  }
 else {
  f_master_solver->get_var_solution();
  ub = f_ub;
  }

 const auto ok = []( int st ) {
  return( ( st == kOK ) || ( st == kLowPrecision ) );
  };

 // the Solver of the recovery is a new one at each call, and so is the time
 // limit it has of its own, which what is left of dblMaxTime can shorten
 const auto shorten = [ this ]( BendersBFunction * bf ) {
  if( f_max_time >= Inf< double >() )
   return;
  const double left = std::max( f_max_time - get_elapsed_time() , 0.0 );
  bf->set_par( Function::dblMaxTime ,
	       std::min( bf->get_dbl_par( Function::dblMaxTime ) , left ) );
  };

 /* Solving a subproblem at the design touches nothing but its own sub-Block,
  * its Solver and its BendersBFunction, as evaluating it does in a round
  * [see compute()], hence the K recoveries run in f_max_thread threads. Each
  * has a BlockSolverConfig of its own, whose Solver come after those of the
  * subproblem, which are not touched, and are detached by the same
  * BlockSolverConfig once cleared; the values are then summed in the order
  * of k, and the first subproblem that fails stops those not yet started. */

 const auto K = v_BF.size();
 std::vector< int > v_st( K , kOK );
 std::vector< double > v_val( K , 0 );
 std::atomic< bool > failed( false );

 parallel_for( K , max_thread( f_max_thread ) , [ & ]( std::size_t k ) {
  if( failed )
   return;
  auto bf = v_BF[ k ];
  if( ! milp ) {
   shorten( bf );
   const int st = bf->compute();
   if( ! ok( st ) ) {
    v_st[ k ] = st;
    failed = true;
    return;
    }
   v_val[ k ] -= bf->get_value();
   }

  auto cfg = Configuration::deserialize( f_RecoveryBSC );
  auto bsc = dynamic_cast< BlockSolverConfig * >( cfg );
  if( ! bsc ) {
   delete cfg;
   throw( std::invalid_argument( _prfx + f_RecoveryBSC +
                                 " is not a BlockSolverConfig" ) );
   }
  bsc->set_diff( BlockSolverConfig::eAddMode );

  auto sub = bf->get_inner_block();
  const auto nslv = sub->get_registered_solvers().size();
  bsc->apply( sub );

  const auto used = bf->get_int_par( BendersBFunction::intSolverIndex );
  bf->set_par( BendersBFunction::intSolverIndex , int( nslv ) );
  shorten( bf );
  const int st = bf->compute();
  // a MILP stopped by its limits with a feasible solution still gives a
  // value that bounds the subproblem, which the gap then accounts for
  const bool stop = ( st == kStopTime ) || ( st == kStopIter );
  if( ok( st ) || ( stop && std::abs( bf->get_value() ) < Inf< double >() ) )
   v_val[ k ] += bf->get_value();
  else {
   v_st[ k ] = st;
   failed = true;
   }
  bf->set_par( BendersBFunction::intSolverIndex , used );

  bsc->clear();
  bsc->apply( sub );
  delete bsc;
  } );

 for( std::size_t k = 0 ; k < K ; ++k )
  if( v_st[ k ] != kOK )
   return( v_st[ k ] );

 for( auto v : v_val )
  ub += v;

 f_ub = ub;
 f_recovered = true;
 if( f_ub - f_value > f_rel_acc * std::max( 1.0 , std::abs( f_value ) ) )
  return( int( kLowPrecision ) );
 return( int( kOK ) );

 }  // end( BendersDecompositionSolver::recover_upper_bound )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::map_back_solution( void )
{
 /* Nothing has to be moved around: the x of the master *are* the Variable of
  * (B), whether the master is (B) itself or the Block it has been grafted
  * into, and the y^k are written by the Solver of each subproblem into the
  * Variable of the inner Block, which are the ones of the original
  * sub-Block. */

 }  // end( BendersDecompositionSolver::map_back_solution )

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::acquire_master_solver( void )
{
 static const std::string _prfx =
                    "BendersDecompositionSolver::acquire_master_solver: ";

 if( f_master_solver )  // it is there already
  return;

 if( f_Mstr_BSCfg.empty() )
  throw( std::logic_error( _prfx + "no BlockSolverConfig for the master" ) );

 auto cfg = Configuration::deserialize( f_Mstr_BSCfg );
 auto bsc = dynamic_cast< BlockSolverConfig * >( cfg );
 if( ! bsc ) {
  delete cfg;
  throw( std::invalid_argument( _prfx + f_Mstr_BSCfg +
                                " is not a BlockSolverConfig" ) );
  }

 if( bsc->get_SolverNames().empty() ) {
  delete bsc;
  throw( std::invalid_argument( _prfx + f_Mstr_BSCfg + " names no Solver" ) );
  }

 auto slvr = Solver::new_Solver( bsc->get_SolverName( 0 ) );
 if( ! slvr ) {
  const auto nm = bsc->get_SolverName( 0 );
  delete bsc;
  throw( std::invalid_argument( _prfx + nm + " is not in the Solver "
                                "factory" ) );
  }

 f_master_solver = dynamic_cast< CDASolver * >( slvr );
 if( ! f_master_solver ) {
  delete slvr;
  delete bsc;
  throw( std::invalid_argument( _prfx + "the master Solver is not a "
                                "CDASolver" ) );
  }

 /* The master Solver writes on the same stream as this one, without which
  * the cutting-plane loop is silent about the only thing that can go wrong
  * in it, i.e., the master problem; this happens *before* the ComputeConfig
  * is applied, so that a configuration naming a log of its own has the last
  * word, as a configuration always has. */

 if( f_log )
  f_master_solver->set_log( f_log );

 if( auto cc = bsc->get_SolverConfig( 0 ) )
  f_master_solver->set_ComputeConfig( cc );

 delete bsc;

 // the time limit of its own the master has, which the one of this Solver
 // can only shorten [see master_time_limit()]
 f_master_max_time = f_master_solver->get_dbl_par( dblMaxTime );

 /* The exclusion list has to be installed *before* the Solver is attached to
  * the master, for it is at that moment that the Block tree is scanned and
  * the model loaded: the subproblems have to be invisible already. */

 if( ! f_ignored.empty() )
  f_master_solver->set_excluded_blocks( & f_ignored );

 f_master->register_Solver( f_master_solver );

 }  // end( BendersDecompositionSolver::acquire_master_solver )

/*--------------------------------------------------------------------------*/

double BendersDecompositionSolver::x_weight( Index i ) const
{
 return( v_x[ i ]->get_Block()->get_constraints_weight( f_Block ) );
 }

/*--------------------------------------------------------------------------*/

void BendersDecompositionSolver::apply_BSCfg( Block * block ,
		 const std::string & fn ,
		 std::vector< std::pair< Block * , Solver * > > & attached )
{
 auto cfg = Configuration::deserialize( fn );

 // applies bsc to blk, recording the Solver it attaches, also those
 // attached before an exception, which dismantle() then detaches
 auto attach = [ & ]( BlockSolverConfig * bsc , Block * blk ) {
  const auto before = blk->get_registered_solvers();
  auto record = [ & ]( void ) {
   for( auto slv : blk->get_registered_solvers() )
    if( std::find( before.begin() , before.end() , slv ) == before.end() )
     attached.emplace_back( blk , slv );
   };
  try {
   bsc->apply( blk );
   }
  catch( ... ) {
   record();
   throw;
   }
  record();
  };

 if( auto bsc = dynamic_cast< BlockSolverConfig * >( cfg ) ) {
  try {
   attach( bsc , block );
   }
  catch( ... ) {
   bsc->clear();
   delete bsc;
   throw;
   }
  bsc->clear();
  delete bsc;
  return;
  }

 /* A "meta-configuration" maps the classname() of a Block to the
  * BlockSolverConfig for it, "*" being that of the classname() it does not
  * name: it is dispatched over the whole sub-tree, father-first, so that
  * subproblems of different types get each the Solver that fits it. */

 auto meta = dynamic_cast< SimpleConfiguration<
                    std::map< std::string , Configuration * > > * >( cfg );
 if( ! meta ) {
  delete cfg;
  throw( std::invalid_argument( "BendersDecompositionSolver::apply_BSCfg: " +
                                fn + " is neither a BlockSolverConfig nor a "
                                "map of them" ) );
  }

 try {
  for_each_by_classname( block , meta->f_value ,
                         [ & ]( Block * blk , Configuration * c ) {
                          if( auto bsc =
                              dynamic_cast< BlockSolverConfig * >( c ) )
                           attach( bsc , blk );
                          } );
  }
 catch( ... ) {
  delete meta;
  throw;
  }

 delete meta;

 }  // end( BendersDecompositionSolver::apply_BSCfg )

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::int_par_ms( idx_type par ) const
{
 return( par - intLastParCDAS + intLastBDSlvPar );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type BendersDecompositionSolver::str_par_ms( idx_type par ) const
{
 return( par - strLastParCDAS + strLastBDSlvPar );
 }

/*--------------------------------------------------------------------------*/
/*-------------- End File BendersDecompositionSolver.cpp -------------------*/
/*--------------------------------------------------------------------------*/
