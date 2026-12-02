# compare_lists.py -- compares the lists of E_0(m), m = 2..5, produced by the three programs:
#   e0_automaton.py (logs e0_m*.log), e0_automaton_alt.py (logs e0_automaton_alt_m*.log), e0_direct.py (logs e0_direct_m*.log),
# and the counts in [6, 6*10^5] with lc_zeros.py (logs lc_zeros_m*.log). Run: python -I compare_lists.py
import ast


def elements(path):
    line = [x for x in open(path, encoding="utf-8") if x.startswith("elements:")][0]
    return ast.literal_eval(line.split(":", 1)[1].strip())


ok = True
for m in (2, 3, 4, 5):
    a = elements("e0_m%d.log" % m)
    b = elements("e0_automaton_alt_m%d.log" % m)
    c = elements("e0_direct_m%d.log" % m)
    head = open("lc_zeros_m%d.log" % m, encoding="utf-8").readline()
    d = int(head.split(":")[1].split()[0])
    inwin = sum(1 for x in a if 6 <= x <= 600000)
    same = (a == b == c) and inwin == d
    ok &= same
    print("m=%d: e0_automaton %d elements (largest %d); e0_automaton_alt %d (largest %d); e0_direct, N <= 2*10^7: %d (largest %d); "
          "in [6, 6*10^5]: %d, lc_zeros: %d; agree: %s" % (m, len(a), a[-1], len(b), b[-1], len(c), c[-1], inwin, d, same))
print("ALL AGREE" if ok else "DISAGREEMENT")
