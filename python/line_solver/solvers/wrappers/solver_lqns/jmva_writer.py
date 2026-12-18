"""
JMVA XML file writer for qnsolver.

This module generates JMVA (JMT MVA) format XML files from NetworkStruct,
which can be processed by the qnsolver command-line tool.
"""

import numpy as np
from xml.etree.ElementTree import Element, SubElement, ElementTree
from xml.dom import minidom
from typing import Dict, Any, Optional
import os

from ....api.sn import NetworkStruct, NodeType
from ....api.sn.demands import sn_get_demands_chain
from line_solver.api.io.errors import LineUnsupportedError, LineUnsupportedValueError


def write_jmva(sn: NetworkStruct, output_path: str, options: Optional[Dict[str, Any]] = None) -> str:
    """
    Write a NetworkStruct to JMVA XML format.

    Args:
        sn: NetworkStruct containing the queueing network model
        output_path: Path to write the JMVA XML file
        options: Optional solver options (method, samples, etc.)

    Returns:
        Path to the written file
    """
    if options is None:
        options = {}

    method = options.get('method', 'default')
    samples = options.get('samples', 10000)

    # Create root element
    model = Element('model')
    model.set('xmlns:xsi', 'http://www.w3.org/2001/XMLSchema-instance')
    model.set('xsi:noNamespaceSchemaLocation', 'JMTmodel.xsd')

    # Get demands per chain using proper chain aggregation
    demands = sn_get_demands_chain(sn)
    Lchain = demands.Lchain      # Dchain in JMVA context = Lchain
    STchain = demands.STchain
    Vchain = demands.Vchain
    refstatchain = np.asarray(demands.refstatchain).ravel().astype(int)
    Nchain = demands.Nchain.flatten()

    # Parameters element
    parameters = SubElement(model, 'parameters')

    # Classes element
    classes = SubElement(parameters, 'classes')
    classes.set('number', str(sn.nchains))

    # Determine source nodes
    sourceid = []
    for i, nt in enumerate(sn.nodetype):
        sourceid.append(nt == NodeType.SOURCE)

    # Add class elements
    for c in range(sn.nchains):
        # Sum of jobs in this chain
        sum_njobs = 0.0
        if sn.chains is not None and c < sn.chains.shape[0]:
            for k in range(sn.chains.shape[1]):
                if sn.chains[c, k] > 0 and k < len(sn.njobs):
                    sum_njobs += sn.njobs[k]

        if np.isfinite(sum_njobs) and not np.isnan(sum_njobs):
            # Closed class
            class_elem = SubElement(classes, 'closedclass')
            class_elem.set('population', str(int(Nchain[c])))
            class_elem.set('name', f'Chain{c+1:02d}')
        else:
            # Open class - calculate arrival rate
            rate_sum = 0.0
            for i, is_source in enumerate(sourceid):
                if is_source:
                    if sn.chains is not None and c < sn.chains.shape[0]:
                        for k in range(sn.chains.shape[1]):
                            if sn.chains[c, k] > 0 and k < sn.rates.shape[1]:
                                rate_sum += sn.rates[i, k]
            class_elem = SubElement(classes, 'openclass')
            class_elem.set('rate', str(rate_sum))
            class_elem.set('name', f'Chain{c+1:02d}')

    # Count stations (excluding sources)
    num_stations = sn.nstations
    for nt in sn.nodetype:
        if nt == NodeType.SOURCE:
            num_stations -= 1

    # Stations element
    stations = SubElement(parameters, 'stations')
    stations.set('number', str(num_stations))

    # Track load-dependent stations
    is_load_dep = [False] * sn.nstations

    # Effective server count per station. A load-dependent scaling reaches JMVA
    # as the c of an <ldstation>, the same encoding the JSIM writer uses:
    # SolverJMT.supportsModelMethod admits only alpha(n) = min(n,c), so max(alpha)
    # is that c. Reading sn.nservers alone wrote a <listation> at nominal service
    # time and dropped the scaling.
    # A Delay carries nservers = inf, so this stays a float throughout.
    c_eff = [float(sn.nservers[i]) if i < len(sn.nservers) else 1.0 for i in range(sn.nstations)]
    if getattr(sn, 'lldscaling', None) is not None:
        lld = np.atleast_2d(np.asarray(sn.lldscaling, dtype=float))
        for i in range(min(sn.nstations, lld.shape[0])):
            if lld.shape[1] > 0:
                c_eff[i] = max(c_eff[i], float(np.max(lld[i, :])))

    # Add station elements
    for i in range(sn.nstations):
        node_idx = int(sn.stationToNode[i])
        node_type = sn.nodetype[node_idx]

        if node_type == NodeType.DELAY:
            stat_elem = SubElement(stations, 'delaystation')
            stat_elem.set('name', sn.nodenames[node_idx])
        elif node_type == NodeType.QUEUE:
            if c_eff[i] == 1:
                is_load_dep[i] = False
                stat_elem = SubElement(stations, 'listation')
            else:
                is_load_dep[i] = True
                stat_elem = SubElement(stations, 'ldstation')
            stat_elem.set('name', sn.nodenames[node_idx])
            stat_elem.set('servers', '1')
        elif node_type == NodeType.SOURCE:
            continue  # Skip sources
        else:
            continue  # Skip other types

        # Service times
        srv_times = SubElement(stat_elem, 'servicetimes')
        for c in range(sn.nchains):
            st_value = STchain[i, c] if i < STchain.shape[0] and c < STchain.shape[1] else 0.0
            if is_load_dep[i]:
                # Load-dependent station
                stat_srv_time = SubElement(srv_times, 'servicetimes')
                stat_srv_time.set('customerclass', f'Chain{c+1:02d}')

                # see _kb/06-solver-catalog.md (Wrappers: "QNS wrapper") for
                # the load-dependent service-time string convention
                # An open chain has no population to stop at, so the rate vector stops at the
                # server count, past which S/min(n,c) is constant (MATLAB writeJMVA, the JAR):
                # summing the finite populations gave 0 there and wrote a ONE-server station
                if any(not np.isfinite(n) for n in Nchain):
                    ld_limit = int(c_eff[i])
                else:
                    ld_limit = int(np.sum(Nchain))
                ld_srv_string = str(st_value)  # n=1: base service time
                for n in range(2, ld_limit + 1):
                    ld_srv_string += f';{st_value / min(n, c_eff[i])}'
                stat_srv_time.text = ld_srv_string
            else:
                stat_srv_time = SubElement(srv_times, 'servicetime')
                stat_srv_time.set('customerclass', f'Chain{c+1:02d}')
                stat_srv_time.text = str(st_value)

        # Visits
        visits = SubElement(stat_elem, 'visits')
        for c in range(sn.nchains):
            visit_elem = SubElement(visits, 'visit')
            visit_elem.set('customerclass', f'Chain{c+1:02d}')

            st_value = STchain[i, c] if i < STchain.shape[0] and c < STchain.shape[1] else 0.0
            l_value = Lchain[i, c] if i < Lchain.shape[0] and c < Lchain.shape[1] else 0.0

            if st_value > 0:
                val = l_value / st_value
            else:
                val = 0.0
            visit_elem.text = str(val)

    # Reference stations
    ref_stations = SubElement(parameters, 'ReferenceStation')
    ref_stations.set('number', str(sn.nchains))

    for c in range(sn.nchains):
        class_ref = SubElement(ref_stations, 'Class')
        class_ref.set('name', f'Chain{c+1:02d}')

        # Get reference station for this chain: JMVA carries one reference
        # station per chain, so the chain anchor is what the document can
        # express (see sn_get_refstat_chain)
        if sn.inchain is not None and c < len(sn.inchain):
            inchain = sn.inchain[c]
            if len(inchain) > 0:
                if sn.refstat is not None:
                    refstat_idx = int(refstatchain[c])
                    # An open chain's refstat is the Source, which the document does not carry;
                    # name the first station that is neither Source nor Sink, as MATLAB does
                    if sn.nodetype[int(sn.stationToNode[refstat_idx])] == NodeType.SOURCE:
                        for j in range(sn.nstations):
                            if sn.nodetype[int(sn.stationToNode[j])] not in (NodeType.SOURCE, NodeType.SINK):
                                refstat_idx = j
                                break
                    node_idx = int(sn.stationToNode[refstat_idx])
                    class_ref.set('refStation', sn.nodenames[node_idx])
                else:
                    class_ref.set('refStation', sn.nodenames[int(sn.stationToNode[0])])
            else:
                class_ref.set('refStation', sn.nodenames[int(sn.stationToNode[0])])
        else:
            class_ref.set('refStation', sn.nodenames[int(sn.stationToNode[0])])

    # Algorithm parameters
    alg_params = SubElement(model, 'algParams')
    alg_type = SubElement(alg_params, 'algType')
    _set_algorithm_name(alg_type, sn, method)
    alg_type.set('tolerance', '1.0E-7')
    alg_type.set('maxSamples', str(samples))
    compare_algs = SubElement(alg_params, 'compareAlgs')
    compare_algs.set('value', 'false')

    # Write to file
    tree = ElementTree(model)

    # Pretty print
    xml_str = minidom.parseString(
        _element_to_string(model)
    ).toprettyxml(indent='  ')

    # Remove extra blank lines
    lines = [line for line in xml_str.split('\n') if line.strip()]
    xml_str = '\n'.join(lines)

    with open(output_path, 'w') as f:
        f.write(xml_str)

    return output_path


def _set_algorithm_name(alg_elem: Element, sn: NetworkStruct, method: str) -> None:
    """Set algorithm name based on method and network characteristics."""
    method = method.lower()

    # Check for multi-server
    has_multi_server = False
    if sn.nservers is not None:
        for ns in sn.nservers:
            if ns > 1 and not np.isinf(ns):
                has_multi_server = True
                break

    # MATLAB writeJMVA.m refuses these six on a multi-server model, since the
    # JMVA implementations of them are single-server only. has_multi_server was
    # computed here and never read, so the model was handed over regardless and
    # the algorithm answered for a station population it cannot represent.
    _SINGLE_SERVER_ONLY = {
        'jmva.recal': 'RECAL',
        'jmva.chow': 'Chow',
        'jmva.bs': 'Bard-Schweitzer',
        'jmva.amva': 'Bard-Schweitzer',
        'jmva.aql': 'AQL',
        'jmva.lin': 'Linearizer',
        'jmva.dmlin': 'De Souza-Muntz Linearizer',
    }
    if method in _SINGLE_SERVER_ONLY:
        if has_multi_server:
            raise LineUnsupportedValueError('%s does not support multi-server stations.' % method, error_id='LINE:unsupported:MultiServer')
        alg_elem.set('name', _SINGLE_SERVER_ONLY[method])
    elif method == 'jmva.comom':
        alg_elem.set('name', 'CoMoM')
    else:
        alg_elem.set('name', 'MVA')


def _element_to_string(elem: Element) -> bytes:
    """Convert Element to string without XML declaration."""
    from xml.etree.ElementTree import tostring
    return tostring(elem, encoding='unicode').encode('utf-8')
