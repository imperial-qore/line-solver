"""
LINE I/O and Model Transformation Module.

This module provides input/output operations and model transformation utilities
for the LINE solver, including:
- Logging and output utilities (line_warning, line_error, line_printf, line_debug)
- JMT import/export (jmt2line, jsim2line, jmva2line return a Network as in MATLAB;
  parse_jmt, parse_jsim, parse_jmva return the dictionary specification; qn2jsimg)
- JMT viewers (jsimg_view, jsimw_view, jmva_view)
- Code generation (qn2python, qn2matlab, lqn2python, lqn2matlab, line2python, line2matlab, qn2java, lqn2java, line2java)
- Model format converters (qn2line, qn2lqn, lqn2qn, mapqn2renv)
- Model adaptation (ModelAdapter, chain aggregation, tagging, fork-join transforms)

Port from:
    - matlab/src/io/

Example usage:
    from line_solver.api.io import (
        line_warning, line_printf, line_verbosity, VerboseLevel,
        qn2python, qn2java,
        ModelAdapter, aggregate_chains, mmt, ht,
        jmt2line, qn2jsimg, jsimg_view
    )

    # Set verbosity
    line_verbosity(VerboseLevel.DEBUG)

    # Print messages
    line_printf("Processing model...\\n")
    line_warning("my_function", "This is a warning: %s", "details")

    # Generate Python code from model
    code = qn2python(model, 'my_model')

    # Generate Java code from model
    java_code = qn2java(model, 'my_model')

    # Export to JMT format and view
    jsimg_file = qn2jsimg(model)
    jsimg_view(jsimg_file)

    # Aggregate chains
    chain_model, alpha, deagg_info = aggregate_chains(model)

    # Transform fork-join networks
    mmt_result = mmt(model)
"""

# Logging utilities
from .attribution import libraries_used, show_library_attribution, solver_libraries
from .citations import CITATIONS, citations_for
from .errors import (
    LineUnsupportedError,
    LineUnsupportedValueError,
    LineNumericalError,
    LineNumericalValueError,
    LineInputError,
    LineExternalError,
    LineInternalError,
    error_id,
    error_id_of,
    is_error_category,
)
from .logging import (
    VerboseLevel,
    LineError,
    LineLogger,
    line_printf,
    line_warning,
    line_warning_always,
    line_error,
    line_debug,
    line_ack,
    line_citation,
    line_verbosity,
    get_logger,
)

# Filesystem helpers
from .sysutils import line_temp_name

import importlib as _importlib

_LAZY_IO_EXPORTS = {
    # JMT I/O
    'JSIMGInfo': '.jmt_io',
    'jmt2line': '.jmt_io',
    'jsim2line': '.jmt_io',
    'jmva2line': '.jmt_io',
    'parse_jmt': '.jmt_io',
    'parse_jsim': '.jmt_io',
    'parse_jmva': '.jmt_io',
    'qn2jsimg': '.jmt_io',
    # JMT Viewers
    'get_jmt_path': '.viewers',
    'jsimg_view': '.viewers',
    'jsimw_view': '.viewers',
    'jmva_view': '.viewers',
    'get_line_viewer_path': '.viewers',
    'line_viewer_view': '.viewers',
    # Code generation
    'qn2python': '.code_gen',
    'qn2matlab': '.code_gen',
    'lqn2python': '.code_gen',
    'lqn2matlab': '.code_gen',
    'line2python': '.code_gen',
    'line2matlab': '.code_gen',
    'sn2python': '.code_gen',
    'qn2java': '.code_gen',
    'lqn2java': '.code_gen',
    'line2java': '.code_gen',
    # Model converters
    'qn2line': '.converters',
    'line2qn': '.converters',
    'qn2lqn': '.converters',
    'lqn2qn': '.converters',
    'lqn2pn': '.converters',
    'mapqn2renv': '.converters',
    'map2renv': '.converters',
    'QN2LQN': '.converters',
    'MAPQN2RENV': '.converters',
    'MAP2RENV': '.converters',
    'RandomEnvironmentModel': '.converters',
    'MMPP2Params': '.converters',
    # Model adapter
    'ModelAdapter': '.model_adapter',
    'DeaggregationInfo': '.model_adapter',
    'TaggedModelResult': '.model_adapter',
    'FESAggregationInfo': '.model_adapter',
    'MMTResult': '.model_adapter',
    'HTResult': '.model_adapter',
    'tag_chain': '.model_adapter',
    'aggregate_chains': '.model_adapter',
    'remove_class': '.model_adapter',
    'sort_forks': '.model_adapter',
    'mmt': '.model_adapter',
    'ht': '.model_adapter',
    'paths': '.model_adapter',
    'paths_cs': '.model_adapter',
    'find_paths': '.model_adapter',
    'find_paths_cs': '.model_adapter',
}


def __getattr__(name):
    submod_name = _LAZY_IO_EXPORTS.get(name)
    if submod_name is not None:
        mod = _importlib.import_module(submod_name, __name__)
        val = getattr(mod, name)
        globals()[name] = val
        return val
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'")

__all__ = [
    'libraries_used',
    'show_library_attribution',
    'solver_libraries',
    'citations_for',
    # Logging
    'VerboseLevel',
    'LineError',
    'LineUnsupportedError',
    'LineUnsupportedValueError',
    'LineNumericalError',
    'LineNumericalValueError',
    'LineInputError',
    'LineExternalError',
    'LineInternalError',
    'error_id',
    'error_id_of',
    'is_error_category',
    'LineLogger',
    'line_printf',
    'line_warning',
    'line_warning_always',
    'line_error',
    'line_debug',
    'line_ack',
    'line_citation',
    'line_verbosity',
    'get_logger',
    # Filesystem helpers
    'line_temp_name',
    # XML I/O
    'NetworkXMLIO',
    'NetworkXMLInfo',
    'export_to_xml',
    'import_from_xml',
    'validate_xml',
    'get_xml_info',
    # JMT I/O
    'JSIMGInfo',
    'jmt2line',
    'jsim2line',
    'jmva2line',
    'parse_jmt',
    'parse_jsim',
    'parse_jmva',
    'qn2jsimg',
    # JMT Viewers
    'get_jmt_path',
    'jsimg_view',
    'jsimw_view',
    'jmva_view',
    'get_line_viewer_path',
    'line_viewer_view',
    # Code generation
    'qn2python',
    'qn2matlab',
    'lqn2python',
    'lqn2matlab',
    'line2python',
    'line2matlab',
    'sn2python',
    'qn2java',
    'lqn2java',
    'line2java',
    # Converters
    'qn2line',
    'line2qn',
    'qn2lqn',
    'lqn2qn',
    'lqn2pn',
    'mapqn2renv',
    'map2renv',
    'QN2LQN',
    'MAPQN2RENV',
    'MAP2RENV',
    'RandomEnvironmentModel',
    'MMPP2Params',
    # Model adapter
    'ModelAdapter',
    'DeaggregationInfo',
    'TaggedModelResult',
    'FESAggregationInfo',
    'MMTResult',
    'HTResult',
    'tag_chain',
    'aggregate_chains',
    'remove_class',
    'sort_forks',
    'mmt',
    'ht',
    'paths',
    'paths_cs',
    'find_paths',
    'find_paths_cs',
]
