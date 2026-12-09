############################################
# Copyright (c) 2026 Microsoft Corporation
#
# Reference checker in Python for the verified Lean checker's certificates.
############################################
"""Reference implementation of the Lean checker's algorithm (lean/Z3Checker), in Python.

It is the specification the Lean code follows step for step, and the oracle its tests compare
against; it is not part of the trusted base. usage: refcheck.py CERTIFICATE

Literal keys. Every literal (a node and a polarity) has a canonical key with the same truth
value under every assignment of the Int and Bool variables:
    ("le", LIN)        LIN <= 0, LIN = (((var, coef), ...), const), coefficients with gcd 1
    ("eq", LIN, POS)   LIN = 0 (POS) or LIN != 0, first coefficient positive, gcd 1
    ("b", NODE, POS)   a Bool variable or its negation
    ("const", VALUE)   a literal without variables
    ("and", KEYS) / ("or", KEYS)   flattened, no constants among KEYS, at least two KEYS
Strict and negated integer inequalities are tightened (t < 0 is t + 1 <= 0), and dividing by the
gcd rounds the constant up, both exact over the integers.
"""
import sys


def lin_add(a, b, scale=1):
    coefs = dict(a[0])
    for v, c in b[0]:
        coefs[v] = coefs.get(v, 0) + scale * c
    return tuple(sorted((v, c) for v, c in coefs.items() if c)), a[1] + scale * b[1]


def lin_neg(a):
    return tuple((v, -c) for v, c in a[0]), -a[1]


def lin_add_const(a, k):
    return a[0], a[1] + k


def norm_le(t):
    """Key tuple of t <= 0 (no gcd division, as lean/Z3Checker)."""
    if not t[0]:
        return ("const", t[1] <= 0)
    return ("le", t)


def norm_eq(t, positive):
    if not t[0]:
        return ("const", (t[1] == 0) == positive)
    if t[0][0][1] < 0:
        t = lin_neg(t)
    return ("eq", t, positive)


# Nested and/or keys with at most this many members are spliced into their parent (Lean:
# Z3Checker.spliceMax).
SPLICE_MAX = 256


class Keys:
    """Hash-consed keys: kn[i] is a key tuple whose "and"/"or" members are key ids; kneg[i] is
    the id of its complement. Node n's positive key id is pos[n] (Lean: Z3Checker.infos)."""

    def __init__(self, nodes):
        self.nodes = nodes
        self.kn, self.kidx, self.kneg = [], {}, []
        self.lins, self.pos = [], []
        self.extend()

    def intern(self, t):
        i = self.kidx.get(t)
        if i is not None:
            return i
        i = len(self.kn)
        self.kn.append(t); self.kidx[t] = i; self.kneg.append(None)
        nt = self.neg_tuple(t)
        j = self.kidx.get(nt)
        if j is None:
            j = len(self.kn)
            self.kn.append(nt); self.kidx[nt] = j; self.kneg.append(i)
        elif self.kneg[j] is None:
            self.kneg[j] = i
        self.kneg[i] = j
        return i

    def neg_tuple(self, t):
        tag = t[0]
        if tag == "le":
            return norm_le(lin_add_const(lin_neg(t[1]), 1))
        if tag in ("eq", "b", "atom"):
            return (tag, t[1], not t[2])
        if tag == "const":
            return ("const", not t[1])
        return ("or" if tag == "and" else "and", tuple(self.kneg[c] for c in t[1]))

    def flatten(self, is_and, ids):
        out = []
        for i in ids:
            t = self.kn[i]
            if t[0] == "const":
                if t[1] == is_and:
                    continue
                return self.intern(("const", not is_and))
            if t[0] == ("and" if is_and else "or") and len(t[1]) <= SPLICE_MAX:
                out.extend(t[1])
            else:
                out.append(i)
        if not out:
            return self.intern(("const", is_and))
        if len(out) == 1:
            return out[0]
        return self.intern(("and" if is_and else "or", tuple(out)))

    def extend(self):
        """Compute lins and positive keys of the nodes not done yet, in order."""
        I, F = self.intern, self.flatten
        while len(self.pos) < len(self.nodes):
            n = len(self.pos)
            kind, args = self.nodes[n]
            # a child not below n reads as (0, false), as in the Lean semantics
            lin = lambda a: self.lins[a] if a < n else ((), 0)
            key = lambda a: self.pos[a] if a < n else I(("const", False))
            neg = lambda a: self.kneg[key(a)]
            L, K = None, None
            if kind == "iv":
                L, K = (((n, 1),), 0), I(("atom", n, True))
            elif kind == "k":
                L, K = ((), args[0]), I(("atom", n, True))
            elif kind in ("+", "-", "~", "*"):
                K = I(("atom", n, True))
                subs = [lin(a) for a in (args[1:] if kind == "*" else args)]
                if all(x is not None for x in subs):
                    if kind == "+":
                        L = ((), 0)
                        for x in subs:
                            L = lin_add(L, x)
                    elif kind == "-":
                        L = subs[0] if subs else None
                        for x in subs[1:]:
                            L = lin_add(L, x, -1)
                    elif kind == "~":
                        L = lin_neg(subs[0])
                    else:
                        L = lin_add(((), 0), subs[0], args[0])
            elif kind == "bv":
                K = I(("b", n, True))
            elif kind == "T":
                K = I(("const", True))
            elif kind == "F":
                K = I(("const", False))
            elif kind == "!":
                K = neg(args[0])
            elif kind == "&":
                K = F(True, [key(a) for a in args])
            elif kind == "|":
                K = F(False, [key(a) for a in args])
            elif kind == "=>":
                K = F(False, [neg(args[0]), key(args[1])])
            elif kind == "<=>":
                a, b = args
                K = F(True, [F(False, [neg(a), key(b)]), F(False, [key(a), neg(b)])])
            elif kind == "xor":
                a, b = args
                K = F(True, [F(False, [key(a), key(b)]), F(False, [neg(a), neg(b)])])
            elif kind == "ite":
                c, a, b = args
                K = F(True, [F(False, [neg(c), key(a)]), F(False, [key(c), key(b)])])
            elif kind in ("<=", "<", ">=", ">", "="):
                la, lb = lin(args[0]), lin(args[1])
                if la is None or lb is None:
                    K = I(("atom", n, True))
                else:
                    d = lin_add(la, lb, -1)
                    if kind == "<=":
                        K = I(norm_le(d))
                    elif kind == "<":
                        K = I(norm_le(lin_add_const(d, 1)))
                    elif kind == ">=":
                        K = I(norm_le(lin_neg(d)))
                    elif kind == ">":
                        K = I(norm_le(lin_add_const(lin_neg(d), 1)))
                    else:
                        K = I(norm_eq(d, True))
            elif kind == "distinct":
                ls = [lin(a) for a in args]
                if len(args) == 2:
                    K = I(("atom", n, True)) if None in ls else I(norm_eq(lin_add(ls[0], ls[1], -1), False))
                elif None in ls:
                    K = I(("atom", n, True))
                else:
                    K = F(True, [I(norm_eq(lin_add(ls[i], ls[j], -1), False))
                                 for i in range(len(ls)) for j in range(i + 1, len(ls))])
            else:
                raise ValueError("unknown node kind %s" % kind)
            self.lins.append(L)
            self.pos.append(K)

    def key(self, n, positive):
        self.extend()
        k = self.pos[n]
        return k if positive else self.kneg[k]

    def lit_key(self, lit):
        return self.key(abs(lit) - 1, lit > 0)

    def neg(self, k):
        return self.kneg[k]

    def implies(self, k, target):
        """Whether key k implies the disjunction of the key ids in target (a set)."""
        memo = {}
        def go(x):
            r = memo.get(x)
            if r is not None:
                return r
            t = self.kn[x]
            if t[0] == "and":
                r = any(go(c) for c in t[1]) or x in target
            elif t[0] == "or":
                r = all(go(c) for c in t[1]) or x in target
            elif t == ("const", False):
                r = True
            else:
                r = x in target
            memo[x] = r
            return r
        return go(k)

    def complemented(self, k, flat):
        n = self.kneg[k]
        t = self.kn[n]
        if t[0] == "or":
            return all(m in flat for m in t[1])
        return n in flat

    def valid(self, keys, fuel=4):
        """Tautology of the disjunction of key ids, splitting the smallest conjunction, at most
        fuel levels deep (Lean: Z3Checker.valid)."""
        if fuel == 0:
            return False
        flat = []
        for k in keys:
            t = self.kn[k]
            if t[0] == "or":
                flat.extend(t[1])
            else:
                flat.append(k)
        fs = set(flat)
        if self.kidx.get(("const", True)) in fs or any(self.complemented(k, fs) for k in flat):
            return True
        best = None
        for k in flat:
            t = self.kn[k]
            if t[0] == "and" and (best is None or len(t[1]) < len(self.kn[best][1])):
                best = k
        if best is None:
            return False
        rest = list(flat)
        rest.remove(best)
        return all(self.valid([m] + rest, fuel - 1) for m in self.kn[best][1])

    def leaves(self, n):
        """The variable nodes under node n (for indexing assertions)."""
        out, stack, seen = set(), [n], set()
        while stack:
            m = stack.pop()
            if m in seen:
                continue
            seen.add(m)
            kind, args = self.nodes[m]
            if kind in ("iv", "bv"):
                out.add(m)
            elif kind not in ("k",):
                stack.extend(args[1:] if kind == "*" else args)
        return out


def farkas_ok(premises, coeffs):
    """Do the coefficients sum the premises (le: t <= 0, eq: t = 0, const) to a contradiction?"""
    if len(coeffs) != len(premises):
        return False
    total = ((), 0)
    for p, c in zip(premises, coeffs):
        if p[0] == "const":
            if c != 0:
                if p[1]:
                    return False
                return True  # a false premise
            continue
        if p[0] == "le" and c < 0:
            return False
        if p[0] == "eq" and not p[2]:
            return False
        total = lin_add(total, p[1], c)
    return not total[0] and total[1] > 0


def check(text):
    lines = text.splitlines()
    if lines[0] != "z3cert 1":
        raise ValueError("not a z3cert 1 certificate")
    nodes, assertions, clauses = [], [], {}
    keys = Keys(nodes)
    stats, empty = {}, False
    for line in lines[1:]:
        if not line:
            continue
        head, rest = line.split(" ", 1) if " " in line else (line, "")
        if head == "n":
            parts = rest.split()
            i, kind = int(parts[0]), parts[1]
            if i != len(nodes):
                raise ValueError("nodes out of order")
            if kind in ("iv", "bv"):
                args = (parts[2],)
            elif kind in ("k",):
                args = (int(parts[2]),)
            elif kind == "*":
                args = (int(parts[2]), int(parts[3]))
            else:
                args = tuple(int(a) for a in parts[2:])
            nodes.append((kind, args))
            continue
        if head == "A":
            assertions.append(int(rest))
            continue
        sections = [s.split() for s in rest.split(" ; ")]
        first = [int(x) for x in sections[0]] if head != "x" else [int(x) for x in sections[0]]
        cid = first[0]
        if head == "a":
            idx, lits = first[1], first[2:]
        else:
            lits = first[1:]
        ok = False
        if head == "o":
            ok = True  # an obligation: a hypothesis of the final theorem
        elif head == "a":
            ok = keys.implies(keys.key(assertions[idx], True), {keys.lit_key(l) for l in lits})
        elif head == "t":
            ok = keys.valid([keys.lit_key(l) for l in lits])
        elif head == "f":
            premises = [keys.kn[keys.neg(keys.lit_key(l))] for l in lits]
            ok = farkas_ok(premises, [int(c) for c in sections[1]])
        elif head == "s":
            premises = [keys.kn[keys.neg(keys.lit_key(l))] for l in lits]
            split = [i for i, p in enumerate(premises) if p[0] == "eq" and not p[2]]
            if len(split) == 1:
                i, t = split[0], premises[split[0]][1]
                below = list(premises); below[i] = ("le", lin_add_const(t, 1))
                above = list(premises); above[i] = ("le", lin_add_const(lin_neg(t), 1))
                ok = farkas_ok(below, [int(c) for c in sections[1]]) and farkas_ok(above, [int(c) for c in sections[2]])
        elif head == "r":
            value = {}
            for l in lits:
                value[-l], value[l] = True, False
            ok = False
            for h in (int(x) for x in sections[1]):
                c = clauses.get(h)
                if c is None:
                    break
                open_lits = [l for l in c if value.get(l) is not False]
                if any(value.get(l) is True for l in c):
                    break
                if not open_lits:
                    ok = True
                    break
                if len(open_lits) != 1:
                    break
                value[open_lits[0]], value[-open_lits[0]] = True, False
        stats[(head, ok)] = stats.get((head, ok), 0) + 1
        if ok:
            clauses[cid] = lits
            if not lits:
                empty = True
                break
    return empty, stats


def main():
    import time
    t = time.time()
    empty, stats = check(open(sys.argv[1]).read())
    print("checked in %.1fs: empty clause %s; steps %s" % (time.time() - t, "derived" if empty else "NOT derived",
                                                             dict(sorted(stats.items()))))
    return empty


if __name__ == "__main__":
    # keys nest deeply (long binary chains); recurse on a big stack
    import threading
    sys.setrecursionlimit(1000000)
    threading.stack_size(1 << 29)
    result = []
    worker = threading.Thread(target=lambda: result.append(main()))
    worker.start()
    worker.join()
    sys.exit(0 if result and result[0] else 1)
