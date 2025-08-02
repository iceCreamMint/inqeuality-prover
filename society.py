import sympy as sp
from sympy.core.relational import Relational
from collections import deque
import itertools


'''
sometimes its faster when you factor before resultanting, especially when the polynomial is large
im pretty sure it preserves zeros so its fine(?)
'''
def xresultant(p, q, mvar):
    f_p = [f for f,_ in sp.factor_list(p)[1]]
    f_q = [f for f,_ in sp.factor_list(q)[1]]
    res = sp.Number(1)
    for p,q in itertools.product(f_p, f_q):
        if isinstance(p, sp.Number) or isinstance(q, sp.Number):
            continue
        res *= sp.resultant(p.primitive()[1],q.primitive()[1], mvar)
    return res


'''
tuned to the exact amount of power i need
'''
def special_subs(expression, e_from, e_to):
    if isinstance(expression, sp.Add):
        final = 0
        for arg in expression.args:
            final += special_subs(arg, e_from, e_to)
        return final
    elif isinstance(expression, sp.Mul):
        final = 1
        for arg in expression.args:
            final *= special_subs(arg, e_from, e_to)
        return final
    elif isinstance(expression, sp.Pow):
        exp_pow, exp_rad = expression.exp.p, expression.exp.q
        if expression.base ** (sp.Number(1)/exp_rad) == e_from:
            return e_to ** exp_pow
        else:
            return special_subs(expression.base, e_from, e_to) ** expression.exp
    else:
        return expression


'''
Takes a list of expressions, returns a list of polynomials which are equivalent to the input without radical and rational functions along with new dummy variables
for rads2 highkey dont recommend putting rationals in here because resultants are slow enough as is
Earlier polynomials in the list are dependent on later ones
'''
def radical_eliminator(seq):
    atoms = [sp.simplify(s) for s in seq] # should i simplify?
    extras = []

    processor = deque(atoms)
    print(atoms)
    while len(processor) > 0: # recursively step through expressions
        term = processor.pop()
        # print(f"processing {term}")
        if isinstance(term, sp.Add) | isinstance(term, sp.Mul):
            for subterm in term.args:
               processor.append(subterm)
        
        if isinstance(term, sp.Pow):
            if term.exp < 0: # rational expression, to catch anything as_numer_denom didnt catch
                # print(f"rational found: {term}")
                extras.append(sp.Dummy())
                new_term = sp.simplify(extras[-1] * sp.Pow(term.base, -term.exp) - 1)  # x**-k = 0 -> u = 0, ux**k - 1 = 0
                # try grobner basis
                atoms.append(new_term)
                processor.append(new_term)

                atoms = [atom.replace(term, extras[-1]) for atom in atoms]
                new_processor = deque() # this is definitely not the best way to do this
                for _ in range(len(processor)):
                    new_processor.append(processor.pop().replace(term, extras[-1]))
                processor = new_processor

            if not isinstance(term.exp, sp.Integer): # radical expression
                # print(f"radical found: {term}")
                _, exp_rad = term.exp.p, term.exp.q
                extras.append(sp.Dummy())
                new_term = sp.simplify(term.base - extras[-1] ** exp_rad) # ...+ x**(p/q) +... = 0 -> ...+ u**p +... = 0, x - u**q = 0
                atoms.append(new_term)
                processor.append(new_term)

                # print(f"substituting {term.base ** (sp.Number(1)/exp_rad)} with {extras[-1]}")
                atoms = [special_subs(atom, term.base ** (sp.Number(1)/exp_rad), extras[-1]) for atom in atoms]
                # print(atoms)
                new_processor = deque() # this is definitely not the best way to do this
                for _ in range(len(processor)):
                    new_processor.append(special_subs(processor.pop(), term.base ** (sp.Number(1)/exp_rad), extras[-1]))
                processor = new_processor
        pass

    return [sp.Poly(atom) for atom in atoms], extras


'''
Through radical_eliminator and resultants converts a radical/rational function into an equivalent polynomial
'''
def rads2(expr):
    expr, dummy = radical_eliminator([expr.as_expr()])
    if len(dummy) == 0:
        return expr[0]

    print(f"rads: {expr} to eliminate variables {dummy}")
    nr = len(dummy)
    # Use resultant to eliminate uu variables
    for i in range(1, nr+1): # the new expr list has nr+1 relations, with the first one being the original equation
        # as a speedup is it possible to get rid of complex roots per resultant?
        print(f"resultant with  {expr[i]} to remove {dummy[i-1]}")
        expr[0] = xresultant(expr[0], expr[i], dummy[i - 1])
        # print(expr[0])

    return sp.simplify(expr[0])


''' 
figures out how many sign alternations the terms of a polynomial has
'''
def alternating_number(poly):
    cf = poly.coeffs()
    m = 0
    for i in range(len(cf) - 1):
        if sp.sign(cf[i]) != sp.sign(cf[i+1]):
            m += 1
    return m


'''
one projection step
most of this program is dedicated to making resultants as small as possible
ccurve stands for combined curve, and its just all the polys multiplied together, its easier to pass
this up and down the cad routine
'''
def cad_proj(curves, mvar): # one projection step
    print(f"down {mvar}")
    # print(f"projecting {curves}")
    f_list = [c for c,_ in curves.factor_list()[1]]
    down_curve = 1
    for f,i in zip(f_list, range(len(f_list))):
        if sp.degree(f, mvar) == 0:
            down_curve *= f
            continue
        print(f"considering {f}")
        # cross resultants
        for g in f_list[i+1:]:
            print(f"...with {g}")
            if sp.degree(g, mvar) == 0:
                continue
            cross_resultant = xresultant(f, g, mvar)
            if not isinstance(cross_resultant, sp.Number):
                cross_resultant = sp.Poly(cross_resultant).primitive()[1]
                resultant_factors = [c for c,_ in cross_resultant.factor_list()[1]]
                for r in resultant_factors:
                    if (alternating_number(r) != 0) or (isinstance(r, sp.Symbol)):
                        down_curve *= r

        # self resultants
        print("...with itself")
        self_resultant = xresultant(f, sp.diff(f), mvar)
        if not isinstance(self_resultant, sp.Number):
            self_resultant = sp.Poly(self_resultant).primitive()[1]
            resultant_factors = [c for c,_ in self_resultant.factor_list()[1]]
            for r in resultant_factors:
                if (alternating_number(r) != 0) or (isinstance(r, sp.Symbol)):
                    down_curve *= r

    # print(down_curve)
    curve_factors = [c for c,_ in down_curve.factor_list()[1]] # i dont like how we repeat the same filtering step three times

    out_curve = 1
    for c in curve_factors:
        out_curve *= c
    return out_curve


'''
the other time monster in cad is zero solving, so the solution is to just like
not do it lmao
but when you dont solve for the zeros you can form lower dimensional cells which disappear under projection
which is why the program only supports unstrict inequalities
'''
def incomplete_cad_sample(curves, mvar):
    # print(f"sampling from {curves}")
    curves = sp.Poly(curves, mvar)
    # print(sp.intervals(curves))
    rri = [(i, s) for (i, s), _ in sp.intervals(curves) if s > 0]
    if len(rri) == 0:
        return [1]
    
    single_sample = []
    for inf, sup in rri:
        # print(f"considering {inf, sup}")
        if inf == sup:
            prec = min(sp.Number(1), inf)
            while sp.count_roots(curves, inf - prec, sup + prec) > 1:
                prec /= 2
            inf -= prec
        else: # why is sp.intervals like this im going to kms
            offset = 1 if curves.subs(mvar, inf) == 0 else 0
            prec = sup - inf
            while sp.count_roots(curves, inf, inf + prec) >= 1 + offset:
                # print(prec)
                prec /= 2
            inf += prec

        single_sample.append(inf)
        # print(f"added {inf}")
    
    single_sample.append(max([s for _,s in rri]) + 2)

    return single_sample


def cad_lift(curr_curves, mvar, curr_subs=None):
    # print(f"lift step\n{curr_curves}\n{mvar}\n{curr_subs}")
    print(f"up {mvar} ({len(curr_subs) if curr_subs else 0} points)")
    new_subs = []
    if curr_subs == None:
        conf_path = incomplete_cad_sample(curr_curves, mvar)
        for c in conf_path:
            new_subs.append({mvar: c})
        return new_subs
    else:
        for conf in curr_subs:
            conf_path = incomplete_cad_sample(curr_curves.subs(conf), mvar)
            for path in conf_path:
                conf[mvar] = path
                new_subs.append(conf.copy())
        return new_subs


def partial_cad(curves, gens):
    l0 = 1
    for c in curves:
        l0 *= c
    
    level_n = [l0]
    gens.sort(key=lambda g: sp.degree(level_n[0], g), reverse=True)
    for gen in gens[:-1]:
        # print("projection step")
        level_n.append(cad_proj(level_n[-1], gen))
    # print(gens)
    # print(level_n)
    print("lift step")
    curr_subs = None
    for mvar, c_list in zip(reversed(gens), reversed(level_n)):
        curr_subs = cad_lift(c_list, mvar, curr_subs)     
    
    # print(curr_subs)
    return curr_subs


'''
Attempts to prove mineq from cond where mineq is an inequality in positive real variables and all ineqs are of the form >= and <=
Further functionality can be extended by calling this multiple times in clever ways
'''
def xprove(mineq, cond=[], gens=None):
    if not gens:
        gens = list(mineq.free_symbols)
    ineqs = [sp.simplify(s, rational=True) for s in [mineq] + cond]
    # print(ineqs)
    # print(gens)

    # consolidate fully into p >= 0
    rels = [p.rel_op for p in ineqs]
    atoms = [p.lhs - p.rhs for p in ineqs]
    # print(atoms)

    ccurve = 1
    for c, r in zip(atoms, rels):
        ccurve *= c if isinstance(r, sp. Ge) else -c
    numer, denom = ccurve.as_numer_denom()
    ccurve = sp.simplify(sp.expand(numer * denom))
    ccurve = rads2(ccurve)
    # print(ccurve)
    
    # factor, generate primitive components
    xl = sp.Poly(ccurve).factor_list()[1]
    xl = [x[0].primitive()[1] for x in xl]
    # print(xl)

    curvefs = []
    # consider only factors with alternating terms
    for l in xl:
        if l != 1 and alternating_number(l) != 0:
            curvefs.append(l)
    curvefs.extend([sp.Poly(x, gens) for x in gens])
    print(curvefs)
    print('proceeding to decompose...')

    sample_points = partial_cad(curvefs, gens)

    valid_samples = []
    invalid_samples = []
    for sample in sample_points:
        # print(sample)
        # print(atoms[0])
        atoms_alg = [atom.subs(sample) for atom in atoms]
        if all(Relational(atom, 0, rel) for atom, rel in zip(atoms_alg[1:], rels[1:])):
            # print(atoms_alg[0])
            # print(rels[0])
            if Relational(atoms_alg[0], 0, rels[0]):
                valid_samples.append(sample)
            else:
                invalid_samples.append(sample)

    if len(invalid_samples) > 0:
        print(f"inequality system does not hold, example: {invalid_samples[0]}")
        return False, invalid_samples
    else:
        print("inequality system holds")
        print(valid_samples)
        return True, []


'''
the clever ways in question:
'''
def yprove(mineq, cond=[], gens=None):
    if not gens:
        gens = list(mineq.free_symbols)
    choose = [1, -1]
    for sign in itertools.product(choose, repeat=len(gens)): # check xprove for every sign permutation
        test_gens = {}
        for i in len(gens):
            test_gens[gens[i]] = sign[i] * gens
        xp_test = xprove(mineq.replace(test_gens), [c.replace(test_gens) for c in cond], gens)
        if not xp_test[0]:
            print(f"does not hold, example {xp_test[1][0]}")
            return False, xp_test[1]
    print("holds")
    return True, []