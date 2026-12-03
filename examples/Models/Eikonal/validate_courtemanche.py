#!/usr/bin/env python3
# Copyright Carlos BRITO PACHECO 2021 - 2026.
# Distributed under the Boost Software License, Version 1.0.
# See LICENSE or https://www.boost.org/LICENSE_1_0.txt.
"""Evaluate the pinned source CellML with SciPy BDF, independently of C++.

Requires NumPy and SciPy. The source model is downloaded only when --cellml
is omitted. Its SHA-256 is checked before interpreting its MathML equations.
Connections, initial values and all 21 ODEs come from the source document;
only the stimulus is replaced by the example's 20 pA/pF pulse over 0--2 ms.
Model provenance and CC BY 3.0 attribution are in ReactionEikonal.md.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar


SOURCE_URL = (
    'https://models.cellml.org/workspace/courtemanche_ramirez_nattel_1998/'
    'rawfile/78335420620450b2eab817577c0faf4450bbf8cb/'
    'courtemanche_ramirez_nattel_1998.cellml'
)
SOURCE_SHA256 = '10c8a66fa537b17f94c93354a793e90fd493b21356a448134172b66fa7a212fc'
CELLML = '{http://www.cellml.org/cellml/1.0#}'
MATHML = '{http://www.w3.org/1998/Math/MathML}'


def source_model(data):
    """Compile only the checked source's arithmetic and piecewise expressions."""
    if hashlib.sha256(data).hexdigest() != SOURCE_SHA256:
        raise ValueError('CellML source does not match the pinned SHA-256')
    root = ET.fromstring(data)
    parents = {}
    variables = {}
    for component in root.findall(CELLML + 'component'):
        for variable in component.findall(CELLML + 'variable'):
            key = (component.get('name'), variable.get('name'))
            parents[key] = key
            variables[key] = variable

    def canonical(key):
        if parents[key] != key:
            parents[key] = canonical(parents[key])
        return parents[key]

    for connection in root.findall(CELLML + 'connection'):
        components = connection.find(CELLML + 'map_components')
        for mapping in connection.findall(CELLML + 'map_variables'):
            first = (components.get('component_1'), mapping.get('variable_1'))
            second = (components.get('component_2'), mapping.get('variable_2'))
            parents[canonical(first)] = canonical(second)
    indices = {key: i for i, key in enumerate(sorted({canonical(k) for k in parents}))}
    constants = np.zeros(len(indices))
    assigned = set()
    for key, variable in variables.items():
        if variable.get('initial_value') is not None:
            index = indices[canonical(key)]
            value = float(variable.get('initial_value'))
            if index in assigned and constants[index] != value:
                raise ValueError('Conflicting connected initial values')
            constants[index] = value
            assigned.add(index)
    algebraic, states = {}, []
    for component in root.findall(CELLML + 'component'):
        name = component.get('name')
        for equation in component.findall(MATHML + 'math/' + MATHML + 'apply'):
            operator, lhs, rhs = equation
            if operator.tag != MATHML + 'eq':
                raise ValueError('Expected source equation')
            if lhs.tag == MATHML + 'ci':
                algebraic[indices[canonical((name, lhs.text.strip()))]] = (name, rhs)
            elif lhs[0].tag == MATHML + 'diff':
                variable = lhs[-1].text.strip()
                states.append((variable, indices[canonical((name, variable))], name, rhs))
            else:
                raise ValueError('Unsupported equation left-hand side')
    if len(states) != 21:
        raise ValueError('Expected the 21-state Courtemanche source model')
    stimulus_index = indices[canonical(('membrane', 'i_st'))]
    time_index = indices[canonical(('environment', 'time'))]

    def expression(node, component):
        kind = node.tag.removeprefix(MATHML)
        if kind == 'ci':
            return f'v[{indices[canonical((component, node.text.strip()))]}]'
        if kind == 'cn':
            value = float(node.text.strip())
            if node.get('type') == 'e-notation':
                value *= 10 ** float(node[0].tail.strip())
            return repr(value)
        if kind == 'piecewise':
            result = expression(node.find(MATHML + 'otherwise')[0], component)
            for piece in reversed(node.findall(MATHML + 'piece')):
                value, condition = (expression(child, component) for child in piece)
                result = f'({value} if {condition} else {result})'
            return result
        if kind != 'apply':
            raise ValueError(f'Unsupported source MathML node: {kind}')
        operator = node[0].tag.removeprefix(MATHML)
        arguments = [expression(child, component) for child in node[1:]]
        infix = {'plus': '+', 'times': '*', 'divide': '/', 'power': '**',
                 'lt': '<', 'leq': '<=', 'geq': '>=', 'eq': '==', 'and': ' and '}
        if operator == 'minus':
            return '(-' + arguments[0] + ')' if len(arguments) == 1 else (
                '(' + '-'.join(arguments) + ')')
        if operator in infix:
            return '(' + infix[operator].join(arguments) + ')'
        functions = {'exp': 'math.exp', 'ln': 'math.log', 'abs': 'abs', 'floor': 'math.floor'}
        if operator in functions and len(arguments) == 1:
            return f'{functions[operator]}({arguments[0]})'
        raise ValueError(f'Unsupported source MathML operator: {operator}')

    lines = ['def rhs(t, y):', '    v = constants.copy()', f'    v[{time_index}] = t',
             f'    v[{stimulus_index}] = stimulus']
    known = assigned | {time_index, stimulus_index} | {index for _, index, _, _ in states}
    for position, (_, index, _, _) in enumerate(states):
        lines.append(f'    v[{index}] = y[{position}]')
    visiting = set()

    def require(index):
        if index in known:
            return
        if index in visiting:
            raise ValueError('Cyclic source algebraic dependency')
        visiting.add(index)
        component, rhs = algebraic[index]
        for identifier in rhs.iter(MATHML + 'ci'):
            require(indices[canonical((component, identifier.text.strip()))])
        lines.append(f'    v[{index}] = {expression(rhs, component)}')
        visiting.remove(index)
        known.add(index)

    for _, _, component, rhs in states:
        for identifier in rhs.iter(MATHML + 'ci'):
            require(indices[canonical((component, identifier.text.strip()))])
    lines.append('    return np.array([' + ','.join(
        expression(rhs, component) for _, _, component, rhs in states) + '])')
    # All executable expressions are built above from a fixed, hash-checked
    # MathML vocabulary; source names and arbitrary source text are never code.
    namespace = {'constants': constants, 'math': math, 'np': np, 'stimulus': 0.0}
    exec(compile('\n'.join(lines), '<pinned Courtemanche MathML>', 'exec'), namespace)
    initial = np.array([constants[index] for _, index, _, _ in states])
    capacitance = constants[indices[canonical(('membrane', 'Cm'))]]
    return namespace, initial, [name for name, _, _, _ in states], capacitance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cellml', type=Path, help='Use a local pinned source instead of downloading')
    parser.add_argument('--output', type=Path, default=Path('CourtemancheReference.json'))
    parser.add_argument('--header', type=Path, help='Regenerate the C++ regression reference')
    args = parser.parse_args()
    data = args.cellml.read_bytes() if args.cellml else urllib.request.urlopen(SOURCE_URL).read()
    namespace, initial, names, capacitance = source_model(data)
    state, peak, peak_time = initial, initial[0], 0.0
    rtol, atol = 1e-9, 1e-11
    for start, end, stimulus in [(0.0, 2.0, -20.0 * capacitance), (2.0, 300.0, 0.0)]:
        namespace['stimulus'] = stimulus
        solution = solve_ivp(namespace['rhs'], (start, end), state, method='BDF',
                             rtol=rtol, atol=atol, max_step=1.0, dense_output=True)
        if not solution.success:
            raise RuntimeError(solution.message)
        state = solution.y[:, -1]
        times = np.linspace(start, end, int(round((end - start) / 0.01)) + 1)
        values = solution.sol(times)[0]
        index = int(np.argmax(values))
        candidates = [(values[index], times[index])]
        if 0 < index < len(times) - 1:
            optimum = minimize_scalar(lambda t: -solution.sol(t)[0],
                                      bounds=(times[index - 1], times[index + 1]),
                                      method='bounded', options={'xatol': 1e-12})
            if not optimum.success:
                raise RuntimeError(optimum.message)
            candidates.append((-optimum.fun, optimum.x))
        phase_peak, phase_time = max(candidates)
        if phase_peak > peak:
            peak, peak_time = phase_peak, phase_time
    result = dict(source_url=SOURCE_URL, source_sha256=SOURCE_SHA256,
                  scipy_version=scipy.__version__, method='BDF', rtol=rtol, atol=atol,
                  stimulus_pA_per_pF=20, stimulus_end_ms=2, end_ms=300,
                  state_names=names, initial_state=initial.tolist(), terminal_state=state.tolist(),
                  peak_voltage_mV=float(peak), peak_time_ms=float(peak_time))
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    if args.header:
        values = ',\n    '.join(format(value, '.17g') for value in state)
        args.header.write_text('''/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 * See LICENSE or https://www.boost.org/LICENSE_1_0.txt.
 */
// Generated by examples/Models/Eikonal/validate_courtemanche.py.
// Pinned CellML SHA-256: ''' + SOURCE_SHA256 + '''
// BDF rtol=1e-9, atol=1e-11; 20 pA/pF over 0--2 ms; resting state to 300 ms.
#ifndef RODIN_TEST_COURTEMANCHE_REFERENCE_H
#define RODIN_TEST_COURTEMANCHE_REFERENCE_H
#include <array>
namespace CourtemancheReference
{
  constexpr std::array<double, 21> TerminalState{
    ''' + values + '''};
  constexpr double PeakVoltage = ''' + format(peak, '.17g') + ''';
}
#endif
''')
    print(f'Peak voltage: {peak:.9f} mV; voltage at 300 ms: {state[0]:.9f} mV')


if __name__ == '__main__':
    main()
