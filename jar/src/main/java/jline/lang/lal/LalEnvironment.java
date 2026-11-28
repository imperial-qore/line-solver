package jline.lang.lal;

import jline.lang.Environment;
import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.nodes.Node;
import jline.lang.processes.Exp;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Experimental environment declarations over a LAL queueing network (Python
 * {@code line_solver.lal.environment}). Declarations: {@code stage NAME
 * CATEGORY NODE CLASS RATE} (a fresh copy of the base network with that
 * station's class service set to Exp(RATE)) and {@code switch FROM TO RATE}.
 */
public final class LalEnvironment {
    private LalEnvironment() {}

    /** Python {@code build_environment(text, base)}; {@code base} is network declaration text. */
    public static Environment buildEnvironment(String text, String base) {
        List<Object[]> rows = LalShlex.rows(text, false);
        if (rows.isEmpty() || ((String[]) rows.get(0)[1]).length != 2
                || !((String[]) rows.get(0)[1])[0].equals("environment")) {
            throw new IllegalArgumentException("expected environment NAME");
        }
        int nstages = 0;
        for (Object[] row : rows.subList(1, rows.size())) {
            if (((String[]) row[1])[0].equals("stage")) nstages++;
        }
        Environment env = new Environment(((String[]) rows.get(0)[1])[1], nstages);
        Map<String, Integer> byName = new LinkedHashMap<String, Integer>();
        for (Object[] row : rows.subList(1, rows.size())) {
            int n = (Integer) row[0];
            String[] w = (String[]) row[1];
            try {
                if (w[0].equals("stage") && w.length == 6) {
                    String name = w[1];
                    if (byName.containsKey(name)) throw new IllegalArgumentException("duplicate stage");
                    Network model = LalNetwork.buildNetwork(LalNetwork.parseNetwork(base));
                    Node station = model.getNodeByName(w[3]);
                    JobClass jobclass = null;
                    for (JobClass c : model.getClasses()) {
                        if (c.getName().equals(w[4])) { jobclass = c; break; }
                    }
                    if (jobclass == null) throw new IllegalArgumentException("no class named " + LalParser.pyRepr(w[4]));
                    if (!(station instanceof jline.lang.nodes.ServiceNode)) {
                        throw new IllegalArgumentException("no station named " + LalParser.pyRepr(w[3]));
                    }
                    ((jline.lang.nodes.ServiceNode) station).setService(jobclass, new Exp(LalShlex.toFloat(w[5])));
                    int idx = byName.size();
                    byName.put(name, idx);
                    env.addStage(idx, name, w[2], model);
                } else if (w[0].equals("switch") && w.length == 4) {
                    env.addTransition(stage(byName, w[1]), stage(byName, w[2]), new Exp(LalShlex.toFloat(w[3])));
                } else {
                    throw new IllegalArgumentException("invalid declaration");
                }
            } catch (IllegalArgumentException e) {
                throw new IllegalArgumentException("line " + n + ": " + e.getMessage(), e);
            }
        }
        // LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
        LalMarkov.checkEnvironment(env);
        return env;
    }

    private static int stage(Map<String, Integer> byName, String name) {
        Integer i = byName.get(name);
        if (i == null) throw LalShlex.keyError(name);
        return i;
    }
}
