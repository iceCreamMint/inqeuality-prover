import re, os, sys, time
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr
from contextlib import contextmanager

from radelim import xprove # <- change this to whatever file ur using

@contextmanager
def suppress_stdout(yes):
    if yes:
        with open(os.devnull, "w") as devnull:
            old_stdout = sys.stdout
            sys.stdout = devnull
            try:  
                yield
            finally:
                sys.stdout = old_stdout
    else:
        yield

def string_to_inequality(ineq_str):
    # Check for <= sign
    if '<=' in repr(ineq_str):
        left, right = ineq_str.split('<=')
        left_expr = sp.sympify(left.strip())
        right_expr = sp.sympify(right.strip())
        return sp.LessThan(left_expr, right_expr)
    # Check for >= sign
    elif '>=' in repr(ineq_str):
        left, right = repr(ineq_str).split('>=')
        left_expr = sp.sympify(left.strip())
        right_expr = sp.sympify(right.strip())
        return sp.GreaterThan(left_expr, right_expr)
    else:
        raise ValueError("The input string does not contain <= or >= sign.")


# might add timing as a thread to allow timeouts
def single_test(ineq, cond, expectation : bool):
    print(f'attempting to prove {str(ineq)} from {str(cond)}, expected {str(expectation)}')
    with suppress_stdout(False):
        start = time.time()
        r = xprove(ineq, cond)[0]
        end = time.time()
    print(f"test pass: {str(r == expectation)}, time taken: {str(end - start)}")
    return r == expectation

if __name__ == '__main__':
    with open('xprovetest copy.txt', 'r') as xprovetest:
        expectation = True
        for line in xprovetest:
            single_cell = line.strip()
            if single_cell == '[True]':
                expectation = True
            elif single_cell == '[False]':
                expectation = False
            elif single_cell == '':
                continue
            else:
                expr_list = [parse_expr(e) for e in re.split(r'[,\]\[]', single_cell) if not (not e or e.isspace())]
                if(len(expr_list) == 1):
                    single_test(expr_list[0], [], expectation)
                else:
                    single_test(expr_list[0], expr_list[1:], expectation)