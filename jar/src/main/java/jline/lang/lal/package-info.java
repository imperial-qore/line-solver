/**
 * LINE Agent Language (LAL): Markovian agents composed through atomic
 * multi-party synchronizations. LAL captures all and only the Markovian models
 * LINE can declare: a composition mixes hand-declared agents (active, weighted
 * passive and immediate transitions, typed variables, functional rates) with
 * embedded LINE models (one agent per node, actions keyed by
 * {@link jline.lang.lal.NodeEvent}); any non-Markovian specification is refused
 * with {@code LINE:unsupported:NonMarkovian} ({@link jline.lang.lal.LalMarkov}).
 *
 * <p>Port of the native Python {@code line_solver.lal} package. A
 * {@link jline.lang.lal.Composition} is analyzed by SolverAG, SolverCTMC,
 * SolverSSA and SolverMAM; it does not produce a NetworkStruct.
 */
package jline.lang.lal;
