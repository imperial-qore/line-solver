/**
 * Stochastic Petri net analysis.
 *
 * <p>Algorithms specific to the SPN formalism, as opposed to the
 * formalism-agnostic decision-diagram machinery in {@link jline.api.mdd}.
 * {@link jline.api.spn.Spn_mdd} turns a Petri net into the reachable set and
 * Kronecker rate descriptor that {@link jline.api.mdd.Mdd_mcd} consumes.
 * {@link jline.api.spn.Spn_sinvariants}, {@link jline.api.spn.Spn_conv},
 * {@link jline.api.spn.Spn_rec_enabled} and {@link jline.api.spn.Spn_metrics}
 * carry the product-form side: the invariant basis, the convolution over its
 * load vector, and the stationary measures read off the MDD-rec masses.</p>
 *
 * <p>Property analysis: {@link jline.api.spn.Spn_tinvariants},
 * {@link jline.api.spn.Spn_siphons}, {@link jline.api.spn.Spn_traps} and
 * {@link jline.api.spn.Spn_structprops} are structural (Farkas T-invariants,
 * minimal siphons and traps with Commoner's property, LP boundedness,
 * conservativeness, consistency, repetitiveness and net classes; they ignore
 * inhibitor arcs, priorities and immediate precedence, listed in
 * {@code ignored}); {@link jline.api.spn.Spn_reachgraph} and
 * {@link jline.api.spn.Spn_reachprops} are behavioural (boundedness,
 * deadlocks, L4 liveness, reversibility on the GSPN reachability graph);
 * {@link jline.api.spn.Spn_properties} aggregates them.</p>
 *
 * <p>References:</p>
 * <ul>
 *   <li>A.S. Miner, G. Ciardo, "Efficient Reachability Set Generation and
 *       Storage Using Decision Diagrams", ICATPN 1999, LNCS 1639, pp.6-25.</li>
 *   <li>S. Balsamo, A. Marin, I. Stojic, "Computation of the normalising
 *       constant for product-form models of distributed systems with
 *       synchronisation", Future Generation Computer Systems 111 (2020)
 *       475-490.</li>
 *   <li>T. Murata, "Petri nets: properties, analysis and applications",
 *       Proc. IEEE 77(4) (1989) 541-580.</li>
 *   <li>J.L. Coleman, W. Henderson, P.G. Taylor, "Product form equilibrium
 *       distributions and a convolution algorithm for stochastic Petri nets",
 *       Performance Evaluation 26(3), 1996, 159-180.</li>
 * </ul>
 *
 * <p>MATLAB twin: {@code matlab/src/api/spn/}. Python twin:
 * {@code python/line_solver/api/spn/}.</p>
 */
package jline.api.spn;
