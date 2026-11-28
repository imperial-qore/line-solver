package jline.lang.lal;

import jline.GlobalConstants;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.io.LQN2QN;
import jline.lang.Element;
import jline.lang.Environment;
import jline.lang.Model;
import jline.lang.Network;
import jline.lang.constant.EventType;
import jline.lang.layered.LayeredNetwork;
import jline.lang.processes.MarkovChain;
import jline.lang.processes.MarkovProcess;
import jline.lang.processes.Markovian;
import jline.lang.workflow.Workflow;
import jline.lang.workflow.WorkflowActivity;
import jline.util.Pair;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

/**
 * Embedding of LINE model objects into a LAL composition (Python {@code lal/embed.py}).
 *
 * <p>A {@code Network} becomes an {@link EmbeddedNetwork} (one agent per node),
 * an {@code Environment} an {@link EmbeddedEnvironment}, and a
 * {@code LayeredNetwork} the embedded network of LINE's own {@code LQN2QN}
 * translation. A {@code MarkovProcess} becomes one agent with a timed action
 * per generator entry, a {@code MarkovChain} one discrete-time agent (the only
 * part its composition may have), and a {@code Workflow} one renewal agent
 * labelled by activity through its series-parallel tree.
 */
public final class LalEmbed {
    private LalEmbed() {}

    /** Name of a LINE object, or the string itself (Python {@code _name_of}). */
    public static String nameOf(Object obj) {
        if (obj instanceof String) return (String) obj;
        if (obj instanceof Element) return ((Element) obj).getName();
        if (obj instanceof Model) return ((Model) obj).getName();
        if (obj instanceof jline.lang.processes.Process) return ((jline.lang.processes.Process) obj).getName();
        throw new IllegalArgumentException("cannot resolve the name of " + obj);
    }

    /** An {@code EventType} from a member or its name (Python {@code _as_event}). */
    public static EventType asEvent(Object event) {
        if (event instanceof EventType) return (EventType) event;
        if (event instanceof String) {
            for (EventType t : EventType.values()) if (t.name().equals(((String) event).toUpperCase())) return t;
        }
        throw new IllegalArgumentException("expected an EventType member, got " + event);
    }

    /** {@code name} when it is a LAL identifier, else {@code fallback}. */
    static String identifierFrom(String name, String fallback) {
        if (name != null && Agent.IDENT.matcher(name).matches()) return name;
        return fallback;
    }

    /**
     * Turn a LINE model object into a LAL part: an {@link Agent} or an
     * {@link EmbeddedPart}.
     *
     * @param prefix part name, or {@code null}
     * @param cutoff open-class cutoff, or {@code null}
     */
    public static Object embedPart(Object model, String prefix, Integer cutoff) {
        if (model instanceof Network) {
            EmbeddedNetwork part = new EmbeddedNetwork((Network) model, prefix == null ? "" : prefix, cutoff);
            if (prefix == null || prefix.isEmpty()) part.setName(identifierFrom(part.getName(), part.getName()));
            return part;
        }
        if (cutoff != null && !(model instanceof Environment) && !(model instanceof LayeredNetwork)) {
            throw new IllegalArgumentException("cutoff applies to models with open classes");
        }
        if (model instanceof MarkovProcess) return markovProcessAgent((MarkovProcess) model, prefix);
        if (model instanceof MarkovChain) return markovChainAgent((MarkovChain) model, prefix);
        if (model instanceof Workflow) return workflowAgent((Workflow) model, prefix);
        if (model instanceof Environment) {
            LalMarkov.checkEnvironment((Environment) model);
            return new EmbeddedEnvironment((Environment) model, prefix == null ? "" : prefix, cutoff);
        }
        if (model instanceof LayeredNetwork) return layeredNetwork((LayeredNetwork) model, prefix, cutoff);
        throw new IllegalArgumentException("LAL cannot embed a " + (model == null ? "null" : model.getClass().getSimpleName())
                + "; expected a Network, Environment, LayeredNetwork, MarkovProcess, MarkovChain or Workflow");
    }

    private static double[][] dense(Matrix m) {
        double[][] out = new double[m.getNumRows()][m.getNumCols()];
        for (int i = 0; i < out.length; i++) for (int j = 0; j < out[i].length; j++) out[i][j] = m.get(i, j);
        return out;
    }

    private static boolean finite(double[][] a) {
        for (double[] r : a) for (double x : r) if (Double.isNaN(x) || Double.isInfinite(x)) return false;
        return true;
    }

    /**
     * One agent for a {@code MarkovProcess}: a timed action per generator entry.
     * Action {@code T_i_j} carries the label {@code <agent>.T[i->j]} (state
     * names come from the state space rows when given). The chain starts
     * uniformly over its states.
     */
    static Agent markovProcessAgent(MarkovProcess mp, String prefix) {
        if (!mp.isFinite()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"), "LAL embeds finite MarkovProcess objects only.");
        }
        double[][] q = dense(mp.getGenerator());
        if (q.length == 0 || q[0].length != q.length || !finite(q)) {
            throw new LineInputException(ErrorId.input("Model"), "MarkovProcess generator must be a finite square matrix.");
        }
        // the JAR names a MarkovProcess by its type ("CTMC"); Python reads no name from it
        String name = prefix != null && !prefix.isEmpty() ? prefix : "MarkovProcess";
        int n = q.length;
        List<String> states = new ArrayList<String>();
        for (int i = 0; i < n; i++) states.add("s" + i);
        Agent agent = new Agent(name, states, states.get(0));
        double[] uniform = new double[n];
        Arrays.fill(uniform, 1.0 / n);
        agent.initialDistribution = uniform;
        List<String> tags = stateTags(mp.getStateSpace(), n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (i != j && q[i][j] > 0) {
                    agent.active(states.get(i), "T_" + i + "_" + j, q[i][j], states.get(j),
                            name + ".T[" + tags.get(i) + "->" + tags.get(j) + "]", 0);
                }
            }
        }
        return agent;
    }

    private static List<String> stateTags(Matrix space, int n) {
        List<String> out = new ArrayList<String>();
        if (space == null || space.isEmpty() || space.getNumRows() != n) {
            for (int i = 0; i < n; i++) out.add(Integer.toString(i));
            return out;
        }
        for (int i = 0; i < n; i++) {
            StringBuilder sb = new StringBuilder("(");
            for (int j = 0; j < space.getNumCols(); j++) {
                if (j > 0) sb.append(',');
                sb.append(LalFormat.pyG(space.get(i, j)));
            }
            out.add(sb.append(')').toString());
        }
        return out;
    }

    /**
     * One discrete-time agent for a {@code MarkovChain}: transition
     * probabilities become per-step weights, self-steps included as observable
     * self-events. A DTMC with matrix P has the stationary law of the CTMC with
     * generator P - I, so the CTMC solver returns its stationary distribution
     * exactly and action throughputs read as per-step frequencies; every method
     * with a time semantics (SSA, transient in time) refuses it.
     */
    static Agent markovChainAgent(MarkovChain mc, String prefix) {
        double[][] p = dense(mc.getTransMat());
        boolean bad = p.length == 0 || p[0].length != p.length;
        if (!bad) {
            for (double[] row : p) {
                double s = 0;
                for (double x : row) {
                    if (x < 0) bad = true;
                    s += x;
                }
                if (!(Math.abs(s - 1.0) <= 1e-8 + 1e-5)) bad = true;
            }
        }
        if (bad) throw new LineInputException(ErrorId.input("Model"), "MarkovChain transition matrix must be square and stochastic.");
        String name = prefix != null && !prefix.isEmpty() ? prefix : "MarkovChain";
        int n = p.length;
        List<String> states = new ArrayList<String>();
        for (int i = 0; i < n; i++) states.add("s" + i);
        Agent agent = new Agent(name, states, states.get(0));
        double[] uniform = new double[n];
        Arrays.fill(uniform, 1.0 / n);
        agent.initialDistribution = uniform;
        agent.discrete = true;
        List<String> tags = stateTags(mc.getStateSpace(), n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (p[i][j] > 0) {
                    agent.active(states.get(i), "T_" + i + "_" + j, p[i][j], states.get(j),
                            name + ".T[" + tags.get(i) + "->" + tags.get(j) + "]", 0);
                }
            }
        }
        return agent;
    }

    /**
     * A labelled absorbing phase-type automaton, for the Workflow embedding
     * (Python {@code _LPH}). Internal moves are {i, j, rate, labels, immediate};
     * absorptions {i, rate, labels, immediate}; an immediate move carries a weight.
     */
    static final class LPH {
        static final class Move {
            final int i, j;
            final double rate;
            final List<String> labels;
            final boolean imm;

            Move(int i, int j, double rate, List<String> labels, boolean imm) {
                this.i = i;
                this.j = j;
                this.rate = rate;
                this.labels = labels;
                this.imm = imm;
            }
        }

        static final class Exit {
            final int i;
            final double rate;
            final List<String> labels;
            final boolean imm;

            Exit(int i, double rate, List<String> labels, boolean imm) {
                this.i = i;
                this.rate = rate;
                this.labels = labels;
                this.imm = imm;
            }
        }

        final int n;
        final double[] alpha;
        final List<Move> internal;
        List<Exit> exits;
        final List<Boolean> immediate;

        LPH(int n, double[] alpha, List<Move> internal, List<Exit> exits, List<Boolean> immediate) {
            this.n = n;
            this.alpha = alpha;
            this.internal = internal;
            this.exits = exits;
            this.immediate = immediate;
        }

        static LPH leaf(String label, Matrix alphaM, Matrix T, boolean zeroTime) {
            if (zeroTime) {
                List<Exit> ex = new ArrayList<Exit>();
                ex.add(new Exit(0, 1.0, Collections.singletonList(label), true));
                return new LPH(1, new double[]{1.0}, new ArrayList<Move>(), ex, new ArrayList<Boolean>(Collections.singletonList(Boolean.TRUE)));
            }
            int n = T.getNumRows();
            double[] alpha = new double[alphaM.getNumElements()];
            double sum = 0;
            for (int k = 0; k < alpha.length; k++) {
                alpha[k] = alphaM.get(k);
                sum += alpha[k];
            }
            for (int k = 0; k < alpha.length; k++) alpha[k] /= sum;
            List<Move> internal = new ArrayList<Move>();
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    if (i != j && T.get(i, j) > 0) internal.add(new Move(i, j, T.get(i, j), Collections.<String>emptyList(), false));
                }
            }
            List<Exit> exits = new ArrayList<Exit>();
            for (int i = 0; i < n; i++) {
                double s = 0;
                for (int j = 0; j < n; j++) s += T.get(i, j);
                double exit = -s;
                if (exit > 0) exits.add(new Exit(i, exit, Collections.singletonList(label), false));
            }
            List<Boolean> imm = new ArrayList<Boolean>();
            for (int i = 0; i < n; i++) imm.add(Boolean.FALSE);
            return new LPH(n, alpha, internal, exits, imm);
        }

        static LPH skip() {
            List<Exit> ex = new ArrayList<Exit>();
            ex.add(new Exit(0, 1.0, Collections.<String>emptyList(), true));
            return new LPH(1, new double[]{1.0}, new ArrayList<Move>(), ex, new ArrayList<Boolean>(Collections.singletonList(Boolean.TRUE)));
        }

        List<Move> shiftedInternal(int k) {
            List<Move> out = new ArrayList<Move>();
            for (Move m : internal) out.add(new Move(m.i + k, m.j + k, m.rate, m.labels, m.imm));
            return out;
        }

        List<Exit> shiftedExits(int k) {
            List<Exit> out = new ArrayList<Exit>();
            for (Exit e : exits) out.add(new Exit(e.i + k, e.rate, e.labels, e.imm));
            return out;
        }

        LPH serial(LPH other) {
            List<Move> internalOut = shiftedInternal(0);
            List<Move> oi = other.shiftedInternal(n);
            List<Exit> oe = other.shiftedExits(n);
            for (Exit e : exits) {
                for (int j = 0; j < other.alpha.length; j++) {
                    if (other.alpha[j] > 0) internalOut.add(new Move(e.i, n + j, e.rate * other.alpha[j], e.labels, e.imm));
                }
            }
            internalOut.addAll(oi);
            double[] a = new double[n + other.n];
            System.arraycopy(alpha, 0, a, 0, n);
            List<Boolean> imm = new ArrayList<Boolean>(immediate);
            imm.addAll(other.immediate);
            return new LPH(n + other.n, a, internalOut, oe, imm);
        }

        LPH parallel(LPH other) {
            final int n1 = n, n2 = other.n;
            List<Move> in = new ArrayList<Move>();
            List<Exit> ex = new ArrayList<Exit>();
            for (Move m : internal) {
                for (int j = 0; j < n2; j++) in.add(new Move(m.i * n2 + j, m.j * n2 + j, m.rate, m.labels, m.imm));
                in.add(new Move(n1 * n2 + m.i, n1 * n2 + m.j, m.rate, m.labels, m.imm));
            }
            for (Move m : other.internal) {
                for (int i = 0; i < n1; i++) in.add(new Move(i * n2 + m.i, i * n2 + m.j, m.rate, m.labels, m.imm));
                in.add(new Move(n1 * n2 + n1 + m.i, n1 * n2 + n1 + m.j, m.rate, m.labels, m.imm));
            }
            for (Exit e : exits) {
                for (int j = 0; j < n2; j++) in.add(new Move(e.i * n2 + j, n1 * n2 + n1 + j, e.rate, e.labels, e.imm));
                ex.add(new Exit(n1 * n2 + e.i, e.rate, e.labels, e.imm));
            }
            for (Exit e : other.exits) {
                for (int i = 0; i < n1; i++) in.add(new Move(i * n2 + e.i, n1 * n2 + i, e.rate, e.labels, e.imm));
                ex.add(new Exit(n1 * n2 + n1 + e.i, e.rate, e.labels, e.imm));
            }
            double[] a = new double[n1 * n2 + n1 + n2];
            for (int i = 0; i < n1; i++) for (int j = 0; j < n2; j++) a[i * n2 + j] = alpha[i] * other.alpha[j];
            List<Boolean> imm = new ArrayList<Boolean>();
            for (int i = 0; i < n1; i++) for (int j = 0; j < n2; j++) imm.add(immediate.get(i) || other.immediate.get(j));
            imm.addAll(immediate);
            imm.addAll(other.immediate);
            return new LPH(a.length, a, in, ex, imm);
        }

        static LPH mixture(List<LPH> kids, double[] probs) {
            List<Move> in = new ArrayList<Move>();
            List<Exit> ex = new ArrayList<Exit>();
            List<Boolean> imm = new ArrayList<Boolean>();
            List<Double> a = new ArrayList<Double>();
            int k = 0;
            for (int c = 0; c < kids.size(); c++) {
                LPH kid = kids.get(c);
                in.addAll(kid.shiftedInternal(k));
                ex.addAll(kid.shiftedExits(k));
                imm.addAll(kid.immediate);
                for (double x : kid.alpha) a.add(probs[c] * x);
                k += kid.n;
            }
            double[] alpha = new double[a.size()];
            for (int i = 0; i < alpha.length; i++) alpha[i] = a.get(i);
            return new LPH(k, alpha, in, ex, imm);
        }

        /** Geometric repetition of mean {@code count}, as {@code Workflow.composeLoopGeometric}. */
        LPH loop(double count) {
            if (count <= 0) return skip();
            if (count < 1) {
                List<LPH> kids = new ArrayList<LPH>();
                kids.add(this);
                kids.add(skip());
                return mixture(kids, new double[]{count, 1.0 - count});
            }
            double p = 1.0 - 1.0 / count;
            List<Move> in = shiftedInternal(0);
            List<Exit> exitsOut = new ArrayList<Exit>();
            for (Exit e : shiftedExits(0)) {
                for (int j = 0; j < alpha.length; j++) {
                    if (alpha[j] > 0) in.add(new Move(e.i, j, e.rate * p * alpha[j], e.labels, e.imm));
                }
                exitsOut.add(new Exit(e.i, e.rate * (1.0 - p), e.labels, e.imm));
            }
            return new LPH(n, alpha.clone(), in, exitsOut, new ArrayList<Boolean>(immediate));
        }
    }

    /**
     * One renewal agent for a {@code Workflow}, labelled by activity. The
     * series-parallel tree is composed as a labelled automaton with the same
     * operators {@code toPH()} uses (serial, AND-parallel, OR-mixture, geometric
     * loop), so its absorption law is the workflow's phase-type law. The
     * completion of activity {@code A} is the event {@code <agent>.A}; the
     * completion of the whole workflow also counts as {@code <agent>.complete}
     * and restarts it from its initial law. Zero-time activities and skipped
     * loop branches are immediate actions. A workflow that is not
     * series-parallel carries LINE's block-reduced law with the workflow
     * completion as its only event.
     */
    static Agent workflowAgent(final Workflow wf, String prefix) {
        String wname = wf.getName() != null ? wf.getName() : "Workflow";
        for (WorkflowActivity activity : wf.getActivities()) {
            for (LalMarkov.Found f : LalMarkov.objectLaws(activity, wname + "." + activity.getName())) {
                LalMarkov.checkMarkovian(f.dist, f.path);
            }
        }
        final String name = prefix != null && !prefix.isEmpty() ? prefix : identifierFrom(wname, "Workflow");
        final Workflow.SPTree tree = wf.getSPTree();
        if (tree == null) {
            Markovian ph = wf.toPH();
            LPH lph = LPH.leaf(name + ".complete", ph.getInitProb(), ph.D(0), false);
            List<LPH.Exit> stripped = new ArrayList<LPH.Exit>();
            for (LPH.Exit e : lph.exits) stripped.add(new LPH.Exit(e.i, e.rate, Collections.<String>emptyList(), e.imm));
            lph.exits = stripped;
            return lphAgent(name, lph);
        }
        return lphAgent(name, buildTree(wf, tree, tree.root, name));
    }

    private static LPH buildTree(Workflow wf, Workflow.SPTree tree, int k, String name) {
        Workflow.SPNode node = tree.nodes.get(k);
        String kind = node.type;
        int[] kids = node.kids;
        if ("leaf".equals(kind)) {
            WorkflowActivity act = wf.getActivities().get(node.act);
            Pair<Matrix, Matrix> rep = act.getPHRepresentation();
            boolean zero = act.getHostDemandMean() <= GlobalConstants.FineTol;
            return LPH.leaf(name + "." + act.getName(), rep.getLeft(), rep.getRight(), zero);
        }
        if ("serial".equals(kind)) {
            LPH out = buildTree(wf, tree, kids[0], name);
            for (int c = 1; c < kids.length; c++) out = out.serial(buildTree(wf, tree, kids[c], name));
            return out;
        }
        if ("par".equals(kind)) {
            LPH out = buildTree(wf, tree, kids[0], name);
            for (int c = 1; c < kids.length; c++) out = out.parallel(buildTree(wf, tree, kids[c], name));
            return out;
        }
        if ("or".equals(kind)) {
            List<LPH> parts = new ArrayList<LPH>();
            for (int c : kids) parts.add(buildTree(wf, tree, c, name));
            return LPH.mixture(parts, node.probs);
        }
        if ("loop".equals(kind)) {
            return buildTree(wf, tree, kids[0], name).loop(node.count);
        }
        throw new LineUnsupportedException(ErrorId.unsupported("Model"), "unknown workflow node type '" + kind + "'");
    }

    /** Renewal agent of a labelled phase-type automaton: absorption restarts it (Python {@code _lph_agent}). */
    private static Agent lphAgent(String name, LPH lph) {
        List<String> states = new ArrayList<String>();
        for (int i = 0; i < lph.n; i++) states.add("p" + i);
        int argmax = 0;
        double sum = 0;
        for (int i = 0; i < lph.alpha.length; i++) {
            if (lph.alpha[i] > lph.alpha[argmax]) argmax = i;
            sum += lph.alpha[i];
        }
        Agent agent = new Agent(name, states, states.get(argmax));
        double[] dist = new double[lph.alpha.length];
        for (int i = 0; i < dist.length; i++) dist[i] = lph.alpha[i] / sum;
        agent.initialDistribution = dist;
        String done = name + ".complete";
        List<Transition> trans = new ArrayList<Transition>();
        for (int k = 0; k < lph.internal.size(); k++) {
            LPH.Move m = lph.internal.get(k);
            if (m.rate > 0) {
                String role = m.imm ? Transition.IMMEDIATE : Transition.ACTIVE;
                if (m.labels.isEmpty()) {
                    trans.add(new Transition(states.get(m.i), "m" + k, role, m.rate, null, states.get(m.j), 0, null));
                } else {
                    trans.add(Transition.tupleLabelled(states.get(m.i), "m" + k, role, m.rate, states.get(m.j), m.labels));
                }
            }
        }
        for (LPH.Exit e : lph.exits) {
            for (int j = 0; j < lph.alpha.length; j++) {
                if (!(lph.alpha[j] > 0)) continue;
                double rate = e.rate * lph.alpha[j];
                if (rate > 0) {
                    List<String> labels = new ArrayList<String>();
                    labels.add(done);
                    labels.addAll(e.labels);
                    trans.add(Transition.tupleLabelled(states.get(e.i), "complete",
                            e.imm ? Transition.IMMEDIATE : Transition.ACTIVE, rate, states.get(j), labels));
                }
            }
        }
        agent.transitions = trans;
        return agent;
    }

    /** Embed a {@code LayeredNetwork} through LINE's own {@code LQN2QN} translation. */
    static EmbeddedNetwork layeredNetwork(LayeredNetwork lqn, String prefix, Integer cutoff) {
        LalMarkov.checkLayered(lqn);
        Network network = LQN2QN.convert(lqn);
        String name = prefix != null && !prefix.isEmpty() ? prefix : identifierFrom(lqn.getName(), "LQN");
        return new EmbeddedNetwork(network, name, cutoff);
    }
}
