"""
Test that website examples produce correct outputs.

This test verifies that all examples shown on the LINE website solver*.html
pages produce the expected outputs. The test reads examples from the
website_examples.json file generated from the documentation HTML pages.
"""

import json
import re
import sys
import io
from pathlib import Path
import pytest


# Stochastic solvers require looser tolerance
STOCHASTIC_SOLVERS = {'JMT', 'SSA', 'LDES'}
DETERMINISTIC_TOLERANCE = 0.01  # 1%
STOCHASTIC_TOLERANCE = 0.30     # 30% - accounts for SSA simulation variance


def find_json_file():
    """Find the website_examples.json file."""
    # Try from python/tests/ directory
    path1 = Path(__file__).parent.parent.parent / 'doc' / 'website_examples.json'
    if path1.exists():
        return path1

    # Try from python/ directory
    path2 = Path(__file__).parent.parent / 'doc' / 'website_examples.json'
    if path2.exists():
        return path2

    raise FileNotFoundError("Cannot find website_examples.json")


def parse_avg_table(text):
    """Parse the LAST avg_table printed in `text`.

    Returns (columns, rows) with `columns` the metric names after Station and
    JobClass and `rows` a dict {(station, jobclass): [values...]}, or None when
    the text holds no table. A pandas print carries a leading integer index
    column, LINE's own print does not; both are accepted.
    """
    lines = text.split('\n')
    header_idx = None
    for idx, line in enumerate(lines):
        tokens = line.split()
        if len(tokens) >= 3 and tokens[0] == 'Station' and tokens[1] == 'JobClass':
            header_idx = idx
    if header_idx is None:
        return None
    columns = lines[header_idx].split()[2:]
    rows = {}
    for line in lines[header_idx + 1:]:
        tokens = line.split()
        if not tokens:
            break
        if len(tokens) == len(columns) + 3 and re.fullmatch(r'\d+', tokens[0]):
            tokens = tokens[1:]
        if len(tokens) != len(columns) + 2:
            break
        try:
            values = [float(t) for t in tokens[2:]]
        except ValueError:
            break
        rows[(tokens[0], tokens[1])] = values
    return columns, rows


def verify_output(actual, expected, solver_name):
    """
    Verify that actual output matches expected output, cell by cell.

    Both outputs are parsed as an avg_table and compared POSITIONALLY: the cell
    (station, class, metric) of the expected table must match the same cell of
    the actual one, within the solver's relative tolerance (an expected zero
    needs |actual| < 0.001). This used to be a set-membership test, so an
    expected value was "found" when ANY number anywhere in the output was close
    to it -- a swapped QLen/RespT, or a value matching another station's, passed.

    Returns (ok, reason).
    """
    if not expected:
        return False, 'no expected output recorded for this example'

    exp_table = parse_avg_table(expected)
    if exp_table is None:
        return False, 'expected output holds no avg_table to compare against'
    act_table = parse_avg_table(actual)
    if act_table is None:
        return False, 'actual output holds no avg_table'

    exp_cols, exp_rows = exp_table
    act_cols, act_rows = act_table
    tolerance = STOCHASTIC_TOLERANCE if solver_name in STOCHASTIC_SOLVERS else DETERMINISTIC_TOLERANCE

    if set(exp_rows) != set(act_rows):
        return False, 'rows differ: expected %s, got %s' % (sorted(exp_rows), sorted(act_rows))
    for col in exp_cols:
        if col not in act_cols:
            return False, 'column %s missing from the actual table' % col
    for key, exp_vals in exp_rows.items():
        act_vals = act_rows[key]
        for ci, col in enumerate(exp_cols):
            e = exp_vals[ci]
            a = act_vals[act_cols.index(col)]
            if e != e:
                continue  # a NaN expected cell carries no value to meet
            if a != a:
                return False, '%s/%s %s: got NaN, expected %g' % (key[0], key[1], col, e)
            if e == 0:
                ok = abs(a) < 0.001
            else:
                ok = abs(a - e) <= tolerance * abs(e)
            if not ok:
                return False, '%s/%s %s: got %g, expected %g' % (key[0], key[1], col, a, e)
    return True, ''


def load_examples():
    """Load examples from JSON file."""
    json_path = find_json_file()
    with open(json_path, 'r', encoding='utf-8') as f:
        return json.load(f)


def extract_first_line(text):
    """Get the first non-empty line."""
    lines = text.split('\n')
    for line in lines:
        line = line.strip()
        if line:
            return line
    return ''


class TestWebsiteExamples:
    """Test class for website examples."""

    @classmethod
    def setup_class(cls):
        """Load examples once for all tests."""
        cls.examples = load_examples()

    def test_all_examples(self):
        """Test all Python examples from the website."""
        total_tests = 0
        passed_tests = 0
        failed_tests = []

        print("\n========================================")
        print("Testing Website Examples (Python)")
        print("========================================\n")

        for solver_name, examples in self.examples.items():
            # Find Python examples
            python_examples = [ex for ex in examples if ex['lang'] == 'python']

            if not python_examples:
                continue

            print(f"Testing {solver_name} solver ({len(python_examples)} examples)...")

            for i, example in enumerate(python_examples, 1):
                test_name = f"{solver_name}_python_{i}"
                total_tests += 1

                try:
                    # Execute the example code
                    code = example['code']
                    expected_output = example['output']

                    # Fix code for exec() context: last expression should be printed
                    # In interactive Python, the last expression is automatically printed,
                    # but exec() doesn't do this. Add explicit print() for the last expression.
                    lines = code.strip().split('\n')
                    last_line = lines[-1].strip()
                    # If last line is an expression (not assignment, import, etc.)
                    if (last_line and
                        not last_line.startswith('#') and
                        not last_line.startswith('import ') and
                        not last_line.startswith('from ') and
                        '=' not in last_line.split('(')[0] and  # Not an assignment
                        not last_line.startswith('print')):
                        # Wrap last line in print()
                        lines[-1] = f'print({last_line})'
                        code = '\n'.join(lines)

                    # Capture output
                    old_stdout = sys.stdout
                    sys.stdout = captured_output = io.StringIO()

                    try:
                        # Execute code
                        exec_globals = {}
                        exec(code, exec_globals)
                    finally:
                        sys.stdout = old_stdout

                    actual_output = captured_output.getvalue()

                    # Verify output
                    ok, reason = verify_output(actual_output, expected_output, solver_name)
                    if ok:
                        passed_tests += 1
                        print(f"  ✓ {test_name}: PASSED")
                    else:
                        failed_tests.append(test_name)
                        print(f"  ✗ {test_name}: FAILED (output mismatch: {reason})")
                        if expected_output:
                            print(f"    Expected output snippet: {extract_first_line(expected_output)}")

                except Exception as e:
                    failed_tests.append(test_name)
                    print(f"  ✗ {test_name}: FAILED ({str(e)})")

            print()

        # Print summary
        print("========================================")
        print("Summary:")
        print(f"  Total tests: {total_tests}")
        print(f"  Passed: {passed_tests}")
        print(f"  Failed: {total_tests - passed_tests}")

        if failed_tests:
            print("\nFailed tests:")
            for test in failed_tests:
                print(f"  - {test}")

        print("========================================\n")

        # Zero examples is not a pass: a website_examples.json with no Python
        # entries (or a renamed 'lang' key) used to satisfy 0 == 0.
        assert total_tests > 0, "no Python examples found in website_examples.json"
        # Assert all tests passed
        assert passed_tests == total_tests, f"{total_tests - passed_tests} out of {total_tests} tests failed."


if __name__ == '__main__':
    # Run tests directly
    test = TestWebsiteExamples()
    test.setup_class()
    test.test_all_examples()
