function value = lal_constant(className, name)
% VALUE = LAL_CONSTANT(CLASSNAME, NAME) constant property NAME of CLASSNAME
%
% Looks NAME up among the Constant properties of a LINE constant class
% (SchedStrategy, RoutingStrategy, ReplacementStrategy, TimingStrategy), the
% MATLAB counterpart of Python getattr(SchedStrategy, name), without eval.
mc = meta.class.fromName(className);
props = mc.PropertyList;
hit = props(strcmp({props.Name}, name) & [props.Constant]);
if isempty(hit)
    error('LINE:input:Model', '%s has no member %s', className, name);
end
value = hit(1).DefaultValue;
end
