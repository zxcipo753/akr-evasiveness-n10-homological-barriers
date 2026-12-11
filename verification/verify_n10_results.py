"""Standalone pure-stdlib zero-assert verifier for our n=10 AKR evasiveness results:
  1. Theorem A (7-connectivity / contractibility): verifies all 106 ten-vertex trees reduce via
     triangle distance-increasing steps to P_10 (which embeds in C_10 = G_1, and comp(G_1) >= G_15).
  2. Theorem B (Exact two-complex triple-3-cycle theorem Cone(t*g - f) over F_3[u]/(u^j)):
     verifies j=1,2,3 Betti on cp14_facets ((90,18),(180,36),(270,54)) and smith_facets
     ((9,18,9),(18,36,18),(27,54,27)), reflection relation a(g-f)s = -(g-f), and F_3-acyclicity
     of our 6-graph g=9 completion and 16-facet Core-400 BI witness.
  3. Barrier D1 (Degree-8 / Degree-34 tree-unicyclic global labelled homology rank test):
     enumerates all 106 trees and 657 connected unicyclic graphs in pure stdlib, verifies Stanley's
     theorem (rank(W_all) = 19/19 for triv, 97/97 for sgn via exact Fraction RREF), and verifies
     d_triv = d_sgn = d*_triv = d*_sgn = 0 on Base, BI, BII, BIII.
  4. Exact involution orbit counts t(k) = (37, 31, 27, 25, 25) and C_2^5 partition orbit counts
     (25, 21, 19, 18, 17, 16, 15).
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parent.parent / "data"

EDGES = tuple((i, j) for i in range(10) for j in range(i + 1, 10))
EDGE_IDX = {e: i for i, e in enumerate(EDGES)}
FULL = (1 << 45) - 1


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def adj_rows(mask):
    rows = [0] * 10
    for i in bits(mask):
        a, b = EDGES[i]
        rows[a] |= 1 << b
        rows[b] |= 1 << a
    return tuple(rows)


def is_connected(mask):
    rows = adj_rows(mask)
    seen = 1
    front = 1
    while front:
        nxt = 0
        for v in bits(front):
            nxt |= rows[v]
        front = nxt & ~seen
        seen |= front
    return seen == 1023


@lru_cache(maxsize=65536)
def canonical(mask):
    rows = adj_rows(mask)

    def refine(cells):
        i = 0
        while i < len(cells):
            splitter = cells[i]
            nxt = []
            for block in cells:
                if not (block & (block - 1)):
                    nxt.append(block)
                    continue
                parts = defaultdict(int)
                for v in bits(block):
                    parts[(rows[v] & splitter).bit_count()] |= 1 << v
                nxt.extend(parts[d] for d in sorted(parts))
            if len(nxt) > len(cells):
                cells = nxt
                i = 0
            else:
                i += 1
        return cells

    def visit(cells):
        cells = refine(cells)
        if len(cells) == 10:
            order = [b.bit_length() - 1 for b in cells]
            return sum(1 << i for i, (a, b) in enumerate(EDGES) if rows[order[a]] & cells[b])
        j = min((j for j, b in enumerate(cells) if b & (b - 1)), key=lambda j: cells[j].bit_count())
        rest = cells[j]
        least = FULL + 1
        while rest:
            flag = rest & -rest
            v = flag.bit_length() - 1
            equiv = sum(1 << w for w in bits(rest) if not ((rows[w] ^ rows[v]) & ~(flag | (1 << w))))
            rest ^= equiv
            key = visit(cells[:j] + [flag, cells[j] ^ flag] + cells[j + 1 :])
            if key < least:
                least = key
        return least

    return visit([1023])


def embeds(sub_mask, host_mask):
    """Exact spanning-subgraph embedding test sub_mask <= host_mask in pure stdlib."""
    if sub_mask == 0:
        return True
    if sub_mask.bit_count() > host_mask.bit_count():
        return False
    s_rows = adj_rows(sub_mask)
    h_rows = adj_rows(host_mask)
    s_deg = [r.bit_count() for r in s_rows]
    h_deg = [r.bit_count() for r in h_rows]
    if any(a > b for a, b in zip(sorted(s_deg), sorted(h_deg))):
        return False
    # Order sub vertices by descending degree, breaking ties by neighbor-degree sum
    order = sorted(range(10), key=lambda v: (-s_deg[v], -sum(s_deg[u] for u in bits(s_rows[v]))))
    # Precompute backward neighbors in order
    pos_of = {v: i for i, v in enumerate(order)}
    back_nb = []
    for i, v in enumerate(order):
        back_nb.append([pos_of[u] for u in bits(s_rows[v]) if pos_of[u] < i])
    placed = [-1] * 10
    cand_init = [sum(1 << w for w in range(10) if h_deg[w] >= s_deg[v]) for v in order]

    def dfs(depth, used_mask):
        if depth == 10:
            return True
        cands = cand_init[depth] & ~used_mask
        for bp in back_nb[depth]:
            cands &= h_rows[placed[bp]]
            if not cands:
                return False
        while cands:
            bit = cands & -cands
            cands ^= bit
            w = bit.bit_length() - 1
            placed[depth] = w
            if dfs(depth + 1, used_mask | bit):
                return True
        return False

    return dfs(0, 0)


def perm_sign(perm):
    inv = 0
    for i in range(10):
        for j in range(i + 1, 10):
            if perm[i] > perm[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def perm_mask_and_eps(mask, perm):
    imgs = []
    nm = 0
    for idx in bits(mask):
        a, b = EDGES[idx]
        u, v = perm[a], perm[b]
        if u > v:
            u, v = v, u
        ni = EDGE_IDX[(u, v)]
        imgs.append(ni)
        nm |= 1 << ni
    inv = 0
    m = len(imgs)
    for i in range(m):
        for j in range(i + 1, m):
            if imgs[i] > imgs[j]:
                inv += 1
    return nm, (-1 if (inv & 1) else 1)


def graph_isomorphisms(m1, m2, stop_after_one=False):
    """Exact pure-stdlib isomorphism/automorphism generator mapping m1 -> m2."""
    r1 = adj_rows(m1)
    r2 = adj_rows(m2)
    d1 = [r.bit_count() for r in r1]
    d2 = [r.bit_count() for r in r2]
    if sorted(d1) != sorted(d2):
        return
    order = sorted(range(10), key=lambda v: (-d1[v], -sum(d1[u] for u in bits(r1[v]))))
    pos_of = {v: i for i, v in enumerate(order)}
    back_yes = [[pos_of[u] for u in bits(r1[v]) if pos_of[u] < i] for i, v in enumerate(order)]
    back_no = [[pos_of[u] for u in range(10) if pos_of[u] < i and not ((r1[v] >> u) & 1)] for i, v in enumerate(order)]
    cand_init = [sum(1 << w for w in range(10) if d2[w] == d1[v]) for v in order]
    placed = [-1] * 10
    found = [False]

    def dfs(depth, used):
        if stop_after_one and found[0]:
            return
        if depth == 10:
            perm = [0] * 10
            for i, v in enumerate(order):
                perm[v] = placed[i]
            found[0] = True
            yield tuple(perm)
            return
        cands = cand_init[depth] & ~used
        for bp in back_yes[depth]:
            cands &= r2[placed[bp]]
            if not cands:
                return
        for bp in back_no[depth]:
            cands &= ~r2[placed[bp]]
            if not cands:
                return
        while cands:
            bit = cands & -cands
            cands ^= bit
            placed[depth] = bit.bit_length() - 1
            yield from dfs(depth + 1, used | bit)
            if stop_after_one and found[0]:
                return

    yield from dfs(0, 0)


def enumerate_10_trees():
    """Enumerate all 106 unlabeled 10-vertex trees in pure stdlib by growing from 1 vertex."""
    # Represent unlabeled trees on k vertices as canonical adjacency masks (k <= 10)
    # Build inductively by attaching a new leaf to each vertex!
    def canon_k(k, edges_set):
        # Embed into 10-vertex canonicalization (extra 10-k vertices are isolated -> preserves iso classes!)
        m = sum(1 << EDGE_IDX[(a, b) if a < b else (b, a)] for a, b in edges_set)
        return canonical(m)

    cur = {frozenset()}  # 1-vertex tree (0 edges on vertex 0)
    cur_reps = {0: frozenset()}
    for k in range(2, 11):
        nxt_reps = {}
        for es in cur_reps.values():
            for v in range(k - 1):
                nes = es | {(v, k - 1)}
                ck = canon_k(k, nes)
                if ck not in nxt_reps:
                    nxt_reps[ck] = nes
        cur_reps = nxt_reps
    trees = sorted(cur_reps.keys())
    check(len(trees) == 106, f"Expected 106 trees, got {len(trees)}")
    return trees


def edge_orbits_of(gens):
    rem = set(range(45))
    orbs = []
    while rem:
        start = min(rem)
        rem.remove(start)
        orb = {start}
        stack = [start]
        while stack:
            idx = stack.pop()
            a, b = EDGES[idx]
            for g in gens:
                u, v = g[a], g[b]
                if u > v:
                    u, v = v, u
                ni = EDGE_IDX[(u, v)]
                if ni in rem:
                    rem.remove(ni)
                    orb.add(ni)
                    stack.append(ni)
        orbs.append(sum(1 << i for i in orb))
    return sorted(orbs)


def circulant(dists):
    m = 0
    for i, (a, b) in enumerate(EDGES):
        d = (b - a) % 10
        d = min(d, 10 - d)
        if d in dists:
            m |= 1 << i
    return m


def pattern_b_seeds_pure():
    cuts_t = [sum(1 << k for k, (a, b) in enumerate(EDGES) if (a < i) != (b < i)) for i in range(1, 6)]
    cuts_u = [FULL ^ c for c in cuts_t]
    g12 = circulant({1, 2})
    g245 = circulant({2, 4, 5})
    g13 = circulant({1, 3})
    g15 = circulant({1, 5})
    lower_max = (g12, g245, cuts_u[0], cuts_u[1], cuts_u[2], cuts_u[3])
    upper_min = (g13, g15, cuts_t[0], cuts_t[1], cuts_t[2], cuts_t[3])
    return lower_max, upper_min, cuts_t, cuts_u


def f3_rank(rows):
    pivots = {}
    for r in rows:
        row = {c: v % 3 for c, v in r.items() if v % 3}
        while row:
            c = min(row)
            if c in pivots:
                piv = pivots[c]
                fac = row[c]
                for pc, pv in piv.items():
                    nv = (row.get(pc, 0) - fac * pv) % 3
                    if nv:
                        row[pc] = nv
                    elif pc in row:
                        del row[pc]
            else:
                if row[c] == 2:
                    row = {pc: (3 - pv) for pc, pv in row.items()}
                pivots[c] = row
                break
    return len(pivots)


def exact_q_rank(col_dicts):
    pivots = {}
    for cd in col_dicts:
        vec = {k: Fraction(v) for k, v in cd.items() if v != 0}
        while vec:
            k = min(vec)
            if k in pivots:
                piv = pivots[k]
                fac = vec[k]
                for pk, pv in piv.items():
                    nv = vec.get(pk, Fraction(0)) - fac * pv
                    if nv:
                        vec[pk] = nv
                    elif pk in vec:
                        del vec[pk]
            else:
                inv = Fraction(1) / vec[k]
                pivots[k] = {pk: pv * inv for pk, pv in vec.items()}
                break
    return len(pivots)


def verify_theorem_a_7_connectivity(trees):
    """Verify every 10-vertex tree reduces via distance-increasing triangle steps to P_10,
    and P_10 <= G_1 (C_10) while G_15 <= comp(G_1)."""
    p10 = sum(1 << EDGE_IDX[(i, i + 1)] for i in range(9))
    p10_can = canonical(p10)
    g1 = circulant({1})
    g15 = circulant({1, 5})
    check(embeds(p10, g1), "P_10 must embed in C_10 = G_1")
    check(embeds(g15, FULL ^ g1), "G_15 must embed in comp(G_1)")
    # For every tree rooted at vertex 0, check sum-of-distances strictly increases under replacing ab or ac by bc!
    reduced = 0
    for tm in trees:
        # Check rooted at 0: compute BFS parent & depth
        rows = adj_rows(tm)
        depth = [-1] * 10
        parent = [-1] * 10
        depth[0] = 0
        q = [0]
        for u in q:
            for v in bits(rows[u]):
                if depth[v] < 0:
                    depth[v] = depth[u] + 1
                    parent[v] = u
                    q.append(v)
        check(all(d >= 0 for d in depth), "Tree not connected")
        # If tm is not a path from 0, some vertex a has >= 2 children b, c
        children = defaultdict(list)
        for v in range(1, 10):
            children[parent[v]].append(v)
        branch = [a for a, ch in children.items() if len(ch) >= 2]
        if not branch:
            check(canonical(tm) == p10_can, "Unbranched rooted tree must be P_10")
            continue
        a = branch[0]
        b, c = children[a][0], children[a][1]
        e_ab = 1 << EDGE_IDX[(a, b) if a < b else (b, a)]
        e_ac = 1 << EDGE_IDX[(a, c) if a < c else (c, a)]
        e_bc = 1 << EDGE_IDX[(b, c) if b < c else (c, b)]
        t_plus = tm | e_bc
        # Verify every edge outside {ab, ac, bc} leaves a disconnected 9-edge graph!
        for e in bits(t_plus):
            eb = 1 << e
            if eb in (e_ab, e_ac, e_bc):
                check(is_connected(t_plus ^ eb), "Triangle edge deletion must remain connected")
            else:
                check(not is_connected(t_plus ^ eb), "Non-triangle edge deletion must disconnect")
        # Verify both replacement trees strictly increase sum of distances from root 0!
        s0 = sum(depth)
        for rem_e in (e_ab, e_ac):
            nt = t_plus ^ rem_e
            nr = adj_rows(nt)
            nd = [-1] * 10
            nd[0] = 0
            nq = [0]
            for u in nq:
                for v in bits(nr[u]):
                    if nd[v] < 0:
                        nd[v] = nd[u] + 1
                        nq.append(v)
            check(sum(nd) > s0, "Replacement tree must strictly increase distance sum")
        reduced += 1
    print(f"Theorem A (7-connectivity): 106/106 trees verified ({reduced} branched -> strict distance increase -> P_10 <= C_10, G_15 <= comp(C_10)).")


def verify_theorem_b_triple3():
    p_gen = (1, 2, 0, 4, 5, 3, 7, 8, 6, 9)
    r_perm = (3, 4, 5, 6, 7, 8, 0, 1, 2, 9)
    r_inv = tuple(r_perm.index(i) for i in range(10))
    s_perm = (3, 4, 5, 0, 1, 2, 6, 7, 8, 9)

    all_orbs = edge_orbits_of([p_gen])
    check(len(all_orbs) == 15, "Triple 3-cycle must have 15 edge orbits")
    s0 = sum(1 << EDGE_IDX[(v, 9)] for v in (0, 1, 2))
    s1 = sum(1 << EDGE_IDX[(v, 9)] for v in (3, 4, 5))
    s2 = sum(1 << EDGE_IDX[(v, 9)] for v in (6, 7, 8))
    check(s0 in all_orbs and s1 in all_orbs and s2 in all_orbs, "Spokes must be orbits")
    I_orbs = [o for o in all_orbs if o not in (s0, s1, s2)]
    oidx = {o: i for i, o in enumerate(I_orbs)}
    r_inv_orb = [oidx[perm_mask_and_eps(o, r_inv)[0]] for o in I_orbs]
    s_orb = [oidx[perm_mask_and_eps(o, s_perm)[0]] for o in I_orbs]
    a_orb = [r_inv_orb[s_orb[i]] for i in range(12)]
    # Verify a o s == r_inv on I_orbs (since a = r_inv o s and s^2 = 1 => a s = r_inv, so a(g-f)s = -(g-f)!)
    check(all(a_orb[s_orb[i]] == r_inv_orb[i] for i in range(12)), "Reflection identity failed")
    check(all(a_orb[a_orb[i]] == i and s_orb[s_orb[i]] == i for i in range(12)), "Involution check failed")

    def face_img(face, operm):
        imgs = [operm[i] for i in bits(face)]
        inv = sum(1 for i in range(len(imgs)) for j in range(i + 1, len(imgs)) if imgs[i] > imgs[j])
        nm = 0
        for x in imgs:
            nm |= 1 << x
        return nm, (2 if (inv & 1) else 1)

    rinv_f = [face_img(m, r_inv_orb) for m in range(4096)]
    U_masks = []
    V_masks = []
    for sub in range(4096):
        m = 0
        for i in bits(sub):
            m |= I_orbs[i]
        U_masks.append(m | s0)
        V_masks.append(m | s0 | s1)
        # Verify K_empty = 2^I (vertex 9 isolated -> disconnected) and K_{0,1,2} = empty (vertex 9 universal -> comp disconnected)
        check(not is_connected(m), "0-spoke face must be disconnected")
        check(not is_connected(FULL ^ (m | s0 | s1 | s2)), "3-spoke face must have disconnected complement")

    def cone_betti(U_bits, V_bits, j_mod):
        U_by_s = [[] for _ in range(13)]
        V_by_s = [[] for _ in range(13)]
        for sub in range(4096):
            s = sub.bit_count()
            if U_bits[sub]:
                U_by_s[s].append(sub)
            if V_bits[sub]:
                V_by_s[s].append(sub)
        imap, dims = {}, {}
        for q in range(-1, 13):
            ul = U_by_s[q + 1] if 0 <= q + 1 <= 12 else []
            vl = V_by_s[q] if 0 <= q <= 12 else []
            im = {}
            c = 0
            for f in ul:
                for a in range(j_mod):
                    im[(0, f, a)] = c
                    c += 1
            for f in vl:
                for a in range(j_mod):
                    im[(1, f, a)] = c
                    c += 1
            imap[q] = im
            dims[q] = c
        ranks = {}
        for q in range(0, 13):
            rows = [defaultdict(int) for _ in range(dims[q - 1])]
            iq, ip = imap[q], imap[q - 1]
            for f in (U_by_s[q + 1] if 0 <= q + 1 <= 12 else []):
                fb = list(bits(f))
                bd = [(f ^ (1 << b), 2 if (pos & 1) else 1) for pos, b in enumerate(fb)]
                for a in range(j_mod):
                    ci = iq[(0, f, a)]
                    for nf, sgn in bd:
                        ri = ip[(0, nf, a)]
                        rows[ri][ci] = (rows[ri][ci] + sgn) % 3
            for f in (V_by_s[q] if 0 <= q <= 12 else []):
                fb = list(bits(f))
                bd = [(f ^ (1 << b), 1 if (pos & 1) else 2) for pos, b in enumerate(fb)]
                gf, gsgn = rinv_f[f]
                for a in range(j_mod):
                    ci = iq[(1, f, a)]
                    for nf, sgn in bd:
                        ri = ip[(1, nf, a)]
                        rows[ri][ci] = (rows[ri][ci] + sgn) % 3
                    rf = ip[(0, f, a)]
                    rows[rf][ci] = (rows[rf][ci] + 2) % 3
                    rg = ip[(0, gf, a)]
                    rows[rg][ci] = (rows[rg][ci] + gsgn) % 3
                    if a + 1 < j_mod:
                        rg1 = ip[(0, gf, a + 1)]
                        rows[rg1][ci] = (rows[rg1][ci] + gsgn) % 3
            ranks[q] = f3_rank([{k: v for k, v in r.items() if v % 3} for r in rows])
        betti = {}
        for q in range(-1, 13):
            b = (dims[q] - ranks.get(q, 0)) - ranks.get(q + 1, 0)
            if b:
                betti[q + 1] = b
        return betti

    # Cache canonical keys of U_masks + V_masks (only ~900 distinct classes!)
    uv_can = {}
    for m in U_masks + V_masks:
        if m not in uv_can:
            uv_can[m] = canonical(m)

    def eval_facets(facet_masks):
        mem = {}
        for c in set(uv_can.values()):
            mem[c] = int(any(embeds(c, f) for f in facet_masks))
        Ub = [mem[uv_can[m]] for m in U_masks]
        Vb = [mem[uv_can[m]] for m in V_masks]
        return Ub, Vb

    # Verify cp14_facets and smith_facets at j=1,2,3!
    cp14_f = [int(w, 16) for w in (DATA / "cp14_facets.txt").read_text().split()]
    smith_f = [int(w, 16) for w in (DATA / "smith_facets.txt").read_text().split()]
    Ub_c, Vb_c = eval_facets(cp14_f)
    check(cone_betti(Ub_c, Vb_c, 1) == {4: 90, 5: 18}, "cp14 j=1 mismatch")
    check(cone_betti(Ub_c, Vb_c, 2) == {4: 180, 5: 36}, "cp14 j=2 mismatch")
    check(cone_betti(Ub_c, Vb_c, 3) == {4: 270, 5: 54}, "cp14 j=3 mismatch")
    Ub_s, Vb_s = eval_facets(smith_f)
    check(cone_betti(Ub_s, Vb_s, 1) == {3: 9, 4: 18, 5: 9}, "smith j=1 mismatch")
    check(cone_betti(Ub_s, Vb_s, 2) == {3: 18, 4: 36, 5: 18}, "smith j=2 mismatch")
    check(cone_betti(Ub_s, Vb_s, 3) == {3: 27, 4: 54, 5: 27}, "smith j=3 mismatch")

    # Verify our 16-facet Core-400 BI witness on g=9 (j=1 and j=3!) and Pattern B + BI pins!
    lower_max, upper_min, _, _ = pattern_b_seeds_pure()
    s_empty = sum(1 << EDGE_IDX[(0, v)] for v in range(1, 9)) | (1 << EDGE_IDX[(8, 9)])
    bi16_f = [int(w, 16) for w in (DATA / "facets_model400_BI.txt").read_text().split()]
    check(len(bi16_f) == 16, "Expected 16 facets in facets_model400_BI.txt")
    for g in lower_max:
        check(any(embeds(g, f) for f in bi16_f), "Core-400 BI witness missing L_0 generator")
    for forb in list(upper_min) + [s_empty]:
        check(not any(embeds(forb, f) for f in bi16_f), "Core-400 BI witness hits forbidden generator")
    Ub_b, Vb_b = eval_facets(bi16_f)
    check(cone_betti(Ub_b, Vb_b, 1) == {}, "Core-400 BI witness failed g=9 j=1 acyclicity")
    check(cone_betti(Ub_b, Vb_b, 3) == {}, "Core-400 BI witness failed g=9 j=3 acyclicity")
    print("Theorem B (Triple-3 two-complex Cone(t*g-f)): cp14 ((90,18),(180,36),(270,54)), smith ((9,18,9),(18,36,18),(27,54,27)), and 16-facet BI witness (j=1,3 acyclic) verified.")


def verify_barrier_d1_tree_unicyclic(trees):
    tree_idx = {m: i for i, m in enumerate(trees)}
    uni_set = set()
    for tm in trees:
        for e in range(45):
            if not ((tm >> e) & 1):
                uni_set.add(canonical(tm | (1 << e)))
    unis = sorted(uni_set)
    check(len(unis) == 657, f"Expected 657 connected unicyclic graphs, got {len(unis)}")

    def surv(mask):
        st = ss = True
        for perm in graph_isomorphisms(mask, mask):
            _, eps = perm_mask_and_eps(mask, perm)
            vs = perm_sign(perm)
            if eps != 1:
                st = False
            if eps * vs != 1:
                ss = False
            if not st and not ss:
                break
        return st, ss

    t_surv = {"triv": [], "sgn": []}
    for i, m in enumerate(trees):
        st, ss = surv(m)
        if st:
            t_surv["triv"].append(i)
        if ss:
            t_surv["sgn"].append(i)
    u_surv = {"triv": [], "sgn": []}
    for i, m in enumerate(unis):
        st, ss = surv(m)
        if st:
            u_surv["triv"].append(i)
        if ss:
            u_surv["sgn"].append(i)
    check((len(t_surv["triv"]), len(t_surv["sgn"])) == (19, 97), "Unexpected surviving tree counts")
    check((len(u_surv["triv"]), len(u_surv["sgn"])) == (158, 501), "Unexpected surviving unicyclic counts")

    rpos = {lam: {ti: r for r, ti in enumerate(t_surv[lam])} for lam in ("triv", "sgn")}
    cols = {"triv": {}, "sgn": {}}
    for lam in ("triv", "sgn"):
        rp = rpos[lam]
        for ui in u_surv[lam]:
            um = unis[ui]
            eu = list(bits(um))
            vec = defaultdict(int)
            for pos, e in enumerate(eu):
                sub = um ^ (1 << e)
                ti = tree_idx.get(canonical(sub), -1)
                if ti < 0 or ti not in rp:
                    continue
                bd_s = -1 if (pos & 1) else 1
                perm = next(graph_isomorphisms(trees[ti], sub, stop_after_one=True))
                nm, eps = perm_mask_and_eps(trees[ti], perm)
                check(nm == sub, "Isomorphism mismatch")
                ls = 1 if lam == "triv" else perm_sign(perm)
                vec[rp[ti]] += bd_s * ls * eps
            cols[lam][ui] = {r: v for r, v in vec.items() if v != 0}

    # Stanley self-test
    for lam, exp_r in (("triv", 19), ("sgn", 97)):
        r_all = exact_q_rank(list(cols[lam].values()))
        check(r_all == exp_r, f"Stanley self-test failed for {lam}: {r_all} != {exp_r}")

    lower_max, upper_min, cuts_t, cuts_u = pattern_b_seeds_pure()
    A2 = cuts_u[1] | (1 << EDGE_IDX[(0, 2)])
    A4 = cuts_u[3] | (1 << EDGE_IDX[(0, 4)])
    D2 = cuts_t[1] & ~(1 << EDGE_IDX[(0, 2)])
    S_empty = sum(1 << EDGE_IDX[(0, v)] for v in range(1, 9)) | (1 << EDGE_IDX[(8, 9)])
    S_empty_c = FULL ^ S_empty

    branches = [
        ("Base", list(lower_max), list(upper_min)),
        ("BI", list(lower_max), list(upper_min) + [S_empty]),
        ("BII", list(lower_max) + [A2], list(upper_min) + [D2]),
        ("BIII", list(lower_max) + [A2, A4, S_empty_c], list(upper_min)),
    ]

    def d_rank(lows, forbs, lam):
        rp = rpos[lam]
        f_rows = [rp[ti] for ti in t_surv[lam] if any(embeds(trees[ti], g) for g in lows)]
        a_cols = [cols[lam][ui] for ui in u_surv[lam] if not any(embeds(f, unis[ui]) for f in forbs)]
        rwu = exact_q_rank(a_cols)
        rsum = exact_q_rank(a_cols + [{r: 1} for r in f_rows])
        return rsum - rwu

    for bname, lows, forbs in branches:
        for lam in ("triv", "sgn"):
            check(d_rank(lows, forbs, lam) == 0, f"Nonzero primal rank on {bname} {lam}")
            check(d_rank([FULL ^ f for f in forbs], [FULL ^ g for g in lows], lam) == 0, f"Nonzero dual rank on {bname} {lam}")
    print("Barrier D1 (Degree-8/34 tree-unicyclic global homology): 106 trees, 657 unicyclics, Stanley rank 19/19 & 97/97, d_triv=d_sgn=d*_triv=d*_sgn=0 across Base/BI/BII/BIII verified.")


def verify_involution_and_c25_orbits():
    # Involution with k transpositions: t(k) = (45 + k + C(10-2k, 2)) / 2
    expected = {1: 37, 2: 31, 3: 27, 4: 25, 5: 25}
    for k, exp_t in expected.items():
        p = list(range(10))
        for i in range(k):
            p[2 * i], p[2 * i + 1] = 2 * i + 1, 2 * i
        t = len(edge_orbits_of([tuple(p)]))
        formula = (45 + k + (10 - 2 * k) * (9 - 2 * k) // 2) // 2
        check(t == exp_t == formula, f"Involution k={k} orbit mismatch")
    # C_2^5 partitions of 5 pairs
    flips = [tuple(i ^ 1 if (i // 2 == b) else i for i in range(10)) for b in range(5)]

    def mul(a, b):
        return tuple(a[b[i]] for i in range(10))

    parts = [
        ((0, 1, 2, 3, 4),),
        ((0, 1, 2, 3), (4,)),
        ((0, 1, 2), (3, 4)),
        ((0, 1, 2), (3,), (4,)),
        ((0, 1), (2, 3), (4,)),
        ((0, 1), (2,), (3,), (4,)),
        ((0,), (1,), (2,), (3,), (4,)),
    ]
    got = []
    for pi in parts:
        gens = []
        for blk in pi:
            g = tuple(range(10))
            for b in blk:
                g = mul(g, flips[b])
            gens.append(g)
        t = len(edge_orbits_of(gens))
        f = 15 + sum(len(blk) * (len(blk) - 1) // 2 for blk in pi)
        check(t == f, f"C_2^5 partition {pi} mismatch: {t} != {f}")
        got.append(t)
    check(got == [25, 21, 19, 18, 17, 16, 15], f"Unexpected C_2^5 orbit sequence: {got}")
    print("Involution & C_2^5 orbit tables verified: t(k)=(37,31,27,25,25), C_2^5 partitions=(25,21,19,18,17,16,15).")


def main():
    trees = enumerate_10_trees()
    verify_theorem_a_7_connectivity(trees)
    verify_theorem_b_triple3()
    verify_barrier_d1_tree_unicyclic(trees)
    verify_involution_and_c25_orbits()
    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
