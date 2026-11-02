/**
 * Workflow Net (WF-net) analysis for LINE.
 *
 * <p>This package provides the WorkflowNet class for modeling and analyzing
 * workflow nets (van der Aalst, 1997) for performance analysis. Workflow nets
 * are Petri nets with a single source place, a single sink place, and the
 * property that every node is on a path from the source to the sink.</p>
 *
 * <p>Key features:</p>
 * <ul>
 *   <li>Structural validation (single source, single sink, strong connectivity)</li>
 *   <li>Soundness checking via reachability graph analysis</li>
 *   <li>Cycle time computation (exact for exponential/PH timing)</li>
 *   <li>Resource-constrained analysis via compilation to Network models</li>
 *   <li>PNML import/export</li>
 * </ul>
 *
 * <p>References:</p>
 * <ul>
 *   <li>W.M.P. van der Aalst, "Modeling Workflows with Petri Nets: A Survey", 1997.</li>
 *   <li>W.M.P. van der Aalst, "The Application of Petri Nets to Workflow Management", 1998.</li>
 * </ul>
 *
 * <p>MATLAB twin: {@code matlab/src/api/wfn/}. Python twin:
 * {@code python/line_solver/api/wfn/}.</p>
 */
package jline.api.wfn;
