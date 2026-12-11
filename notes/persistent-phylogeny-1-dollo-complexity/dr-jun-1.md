# A boundary algorithm for persistent phylogeny

**Research note for the 1-Dollo decision problem.** This gives a restricted parameterized algorithm. The general P versus NP-complete question remains unresolved here. The arguments below are mathematical proofs for review, with executable checks. The boundary lemma is formalized in Lean. The algorithm and complexity proof are for human review.

## Statement

Consider m indexed rows and n binary columns. The support of a column consists of its positive rows. For any integer k ≥ 2, form the graph H on all m rows by making each nonconstant support of size 2 through k a clique. Write c for the number of components, including isolated rows. Call the supports used to build H small.

**Proposition.** Recognition can be done in time and space bounded by 2^O(k+c) times a polynomial in the input size. Larger supports are allowed and remain active in all topology checks. If every nonconstant support has size at most k, the bound improves to 2^O(k) times a polynomial, regardless of c.

This extends the setting of the two-positive component argument in [mt211211's note, desk #982](https://github.com/mt211211/left-to-solve-biology/blob/de4a4b46a97ce9f93980dc188f8e98c26078b2b0/notes/persistent-phylogeny-1-dollo-complexity/mt211211-2.md). It builds on the topology observation in desk #367 and the indexed-input conventions of [PR #69](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/69). The unrestricted problem is discussed in [Feng and El-Kebir, 2026](https://doi.org/10.1186/s13015-026-00303-2). This note does not assess the general algorithm claimed in [arXiv 1611.01017](https://arxiv.org/abs/1611.01017).

## Topology test

Take a rooted full binary tree with an incoming stem and each row at a leaf. An event tree can be refined to this form with unchanged edges. Duplicate rows may be copied at a leaf. Conversely multiple state changes can be placed on a subdivided edge. A zero column can have a gain followed by a loss before the observed tree. The empty collection of rows and ragged inputs are rejected as in PR #69.

A nonempty support S must equal its least containing clade M(S) minus an optional loss clade. Indeed, the minimal clade is inside any possible gain and its missing leaves form either the original loss clade or the empty set. The converse is immediate from placing those events. All clades here are sets of leaves. Two clades are disjoint or nested.

For a fork with child sets A,B, use the global S. If A is mixed and there is a positive outside A, then B must be entirely positive. Impose this condition in both directions. Necessity follows since the gain includes the fork and the loss intersects A without containing it. For sufficiency consider the zeros inside M(S). If nonempty, take the least clade L covering them. If L also contains a positive, its two children both contain zeros. When L=M(S), the two children both contain positives by minimality. Otherwise a positive lies outside L by minimality of M(S). Either way, the fork test fails. Thus L contains only the zeros, so one loss suffices. Placement for each column is independent once the topology is fixed.

## Boundary lemma

A small support S crosses a clade A when it meets A and its exterior. Then M(S) contains A. Consequently A minus S is empty or a clade. Define F(A) to be the union of the traces S intersect A of crossing small supports. This equals the set of vertices of A with an H neighbor outside A.

Set b = 2(k−1). When |A| > b, each crossing trace has size at most k−1. Hence the corresponding differences are clades of size strictly larger than half of A. They meet pairwise and are nested. If there is at least one, the union of traces is the largest trace, so F(A) is contained in a single small support. In particular, for *any* clade D, |F(D)| ≤ b, using the trivial bound for |D| ≤ b.

## Why few components remain after removing the boundary

For a small support E the closed H neighborhood N[E] is the union of all small supports meeting E. In any yes-instance it has size at most 4k−3. Choose among those supports a T with M(T) of greatest size and write G=M(T). Then M(E) lies in G, and each M(S) for S meeting E lies in G because it intersects G and has no greater size. Write L=G minus T.

* If L is empty or disjoint from E, every contribution to N[E] in L comes from a support crossing L. Therefore |N[E]| ≤ k+b.
* If L meets E, L is properly inside M(E) since T meets E. Outside M(E) at most k−1 leaves of G remain, all belonging to T. Inside M(E) count E and the traces in M(E) minus E, which is a loss clade if nonempty. Every contributing support there also meets E. Thus |N[E]| ≤ (k−1)+k+b = 4k−3.

A violation is a rejection certificate. For F contained in E, every component of H minus F that is a fragment of a component touching F has a neighbor in F. Distinct fragments use distinct vertices in N[E]. Therefore H minus F has at most c+4k−3 components. The bound also holds for empty F.

## Construction and complexity

1. Enumerate the empty boundary and all subsets of every small support. For each F enumerate F together with each union of components of H minus F. Keep sets of size greater than b. For any large witness clade A this includes A, because no edge joins A minus F(A) to the exterior of A. The number of listed sets is at most (1+n 2^k)2^(c+4k−3).
2. Include small clades by closing under nonempty subsets of certain regions. If the root has size at most 2b, use its entire power set. Otherwise any maximal small clade has a large parent. If the parent has size at most 2b, use that parent. If larger, its other child is large, so take the difference of those two listed sets. Use only differences of size at most b. This covers every small descendant. Even enumerating all pairs of listed sets and all subsets of each small region preserves the claimed time bound.
3. Process the resulting list by increasing size. Mark singletons and then each union of two disjoint marked children passing all global fork tests. A marked root yields an explicit topology. Completeness follows because the list contains every clade of any witness. For soundness, the constructed tree passes every fork. Products of a fixed number of list sizes preserve 2^O(k+c) times a polynomial.
4. If all nonconstant supports have size at most k, each is confined to one component. Restrict a witness to any component and suppress unary nodes. Clades restrict to clades or the empty set, so every nonempty restricted character remains feasible. In the other direction join the component trees below a new root, put constant events on the stem, and place the other events inside their components. This proves the bound independent of c. This last step would be invalid with arbitrary additional columns.

## Lean-checked scope

The file `Boundary.lean` imports Std and checks on Lean 4.33.1 with `lean Boundary.lean`. Its theorem `DolloBoundary.boundary_exact` takes a laminar clade family, a clade A, a row list covering the universe, and a nonempty list of realized supports of size at most k crossing A. A support is written as a gain clade minus a loss clade, allowing the empty clade for an unused loss. The theorem proves the union of internal traces equals one trace if |A| > 2(k−1). With a complete list of crossing supports this is the boundary claim. The theorem does not formalize the topology conversion, neighborhood estimate, DP, asymptotic analysis, or Turing machine model of PR #69.

## Reproduction

Use Python 3.12. The files require only the standard library.

- Run `python3 -B crosscheck.py` to compare the algorithm with direct gain-minus-loss placement on every rooted binary tree for each test size up to seven. The tests cover 8,658 input cases, including all informative support families through four rows, all triple families on five rows, and seeded random cases. Counts include repeated test cases. Witnesses are tested against explicit clade differences.
- Run `python3 -B stress.py` to compare with full subset recursion on 716 cases with 9 to 13 rows. These tests exercise the large-clade pruning at k=3 and k=4. They share the fork criterion with the pruned solver. The matched outputs are in tests.json and stress.json.
- The 80-row sliding-triple example has supports {i,i+1,i+2}. Its graph from pairs alone has 80 components. At k=3 the graph is connected. The code lists 1,004 candidate clades versus 2^80−1 unconstrained nonempty subsets. This is one structured example, with no general speedup claim.

The main routine returns an indexed binary topology or None. Use `matrix(rows,k)` for a rectangular list of binary rows. For support masks use `solve(m,masks,k)` or `bounded(m,masks,k)` in the bounded-support setting. Bit i refers to row i, starting at zero. A one-leaf result can be integer zero, so test explicitly for None.

## Reproducible files

Save each fenced block using its heading. The first block targets Lean 4.33.1 with the standard library. The scripts share a directory. No network access or third-party Python package is needed.

### Boundary.lean

```lean
import Std

/- A boundary lemma for the 1-Dollo clade search.
   Rows may be indexed by an arbitrary type. C is a laminar family containing
   the empty set. The conclusion concerns any list of small supports crossing A.
   No assertion about the complexity of unrestricted 1-Dollo is made here. -/
set_option autoImplicit false
namespace DolloBoundary
open Classical

variable {α : Type}
abbrev Region (α : Type) := α → Prop

def Sub (A B : Region α) : Prop := ∀ x, A x → B x
def Diff (A B : Region α) : Region α := fun x => A x ∧ ¬B x
def Meet (A B : Region α) : Prop := ∃ x, A x ∧ B x
def Laminar (C : Region α → Prop) : Prop :=
  ∀ A B, C A → C B → Meet A B → Sub A B ∨ Sub B A

def Realized (C : Region α → Prop) (S : Region α) : Prop :=
  ∃ G L, C G ∧ C L ∧ Sub L G ∧ (∀ x, S x ↔ G x ∧ ¬ L x)

def Cross (A S : Region α) : Prop := Meet A S ∧ (∃ x, S x ∧ ¬ A x)

noncomputable def cardOn (xs : List α) (S : Region α) : Nat :=
  match xs with
  | [] => 0
  | x :: t => (if S x then 1 else 0) + cardOn t S

theorem cover_bound (xs : List α) (A S T : Region α)
    (h : ∀ x, A x → S x ∨ T x) :
    cardOn xs A ≤ cardOn xs S + cardOn xs T := by
  induction xs with
  | nil => simp [cardOn]
  | cons x t ih =>
    have hh := h x
    simp only [cardOn]
    by_cases ha : A x
    · rcases hh ha with hs | ht
      · simp only [if_pos ha, if_pos hs]
        omega
      · simp only [if_pos ha, if_pos ht]
        omega
    · simp only [if_neg ha]
      omega

theorem missing_clade {C : Region α → Prop} (hl : Laminar C)
    {A S : Region α} (ha : C A) (hc : Cross A S) (hr : Realized C S)
    (hm : ∃ z, A z ∧ ¬ S z) : C (Diff A S) := by
  obtain ⟨G,L,hg,hL,_,eq⟩ := hr
  obtain ⟨⟨x,ax,sx⟩,y,sy,ny⟩ := hc
  have sub : Sub A G := by
    rcases hl A G ha hg ⟨x,ax,((eq x).mp sx).1⟩ with h|h
    · exact h
    · exact (ny (h y ((eq y).mp sy).1)).elim
  obtain ⟨z,az,nz⟩ := hm
  have lz : L z := Classical.byContradiction fun nl => nz ((eq z).mpr ⟨sub z az,nl⟩)
  have inner : Sub L A := by
    rcases hl A L ha hL ⟨z,az,lz⟩ with h|h
    · exact (((eq x).mp sx).2 (h x ax)).elim
    · exact h
  have ident : Diff A S = L := by
    funext w
    apply propext
    constructor
    · intro h
      exact Classical.byContradiction fun nl => h.2 ((eq w).mpr ⟨sub w h.1,nl⟩)
    · intro hw
      exact ⟨inner w hw,fun sw => ((eq w).mp sw).2 hw⟩
  rw [ident]
  exact hL

def TraceSub (A S T : Region α) : Prop := ∀ x, A x → S x → T x

theorem comparable {C : Region α → Prop} (hl : Laminar C) (xs : List α)
    {A S T : Region α} {k : Nat} (ha : C A) (large : 2*(k-1) < cardOn xs A)
    (hs : Cross A S ∧ Realized C S ∧ cardOn xs (fun x => A x ∧ S x) ≤ k-1)
    (ht : Cross A T ∧ Realized C T ∧ cardOn xs (fun x => A x ∧ T x) ≤ k-1) :
    TraceSub A S T ∨ TraceSub A T S := by
  have ex : ∃ x, A x ∧ ¬ S x ∧ ¬ T x := by
    apply Classical.byContradiction
    intro h
    have cov := cover_bound xs A (fun x => A x ∧ S x) (fun x => A x ∧ T x)
      (by
        intro x ax
        by_cases sx : S x
        · exact Or.inl ⟨ax,sx⟩
        · exact Or.inr ⟨ax,Classical.byContradiction fun tx => h ⟨x,ax,sx,tx⟩⟩)
    have es := hs.2.2
    have et := ht.2.2
    omega
  obtain ⟨x,ax,sx,tx⟩ := ex
  have cs := missing_clade hl ha hs.1 hs.2.1 ⟨x,ax,sx⟩
  have ct := missing_clade hl ha ht.1 ht.2.1 ⟨x,ax,tx⟩
  rcases hl _ _ cs ct ⟨x,⟨ax,sx⟩,⟨ax,tx⟩⟩ with h|h
  · exact Or.inr fun y ay ty => Classical.byContradiction fun sy => (h y ⟨ay,sy⟩).2 ty
  · exact Or.inl fun y ay sy => Classical.byContradiction fun ty => (h y ⟨ay,ty⟩).2 sy

theorem boundary {C : Region α → Prop} (hl : Laminar C) (xs : List α)
    {A : Region α} {k : Nat} (ha : C A) (large : 2*(k-1) < cardOn xs A)
    (ss : List (Region α))
    (valid : ∀ S ∈ ss, Cross A S ∧ Realized C S ∧ cardOn xs (fun x => A x ∧ S x) ≤ k-1) :
    ss = [] ∨ ∃ T ∈ ss, ∀ S ∈ ss, TraceSub A S T := by
  induction ss with
  | nil => exact Or.inl rfl
  | cons s tail ih =>
    right
    have prv := ih (fun t ht => valid t (List.mem_cons_of_mem _ ht))
    rcases prv with h | ⟨t,ht,dominates⟩
    · subst tail
      refine ⟨s, by simp, ?_⟩
      intro u hu
      have e : u = s := by simpa using hu
      subst u
      exact fun _ _ hx => hx
    · have st := comparable hl xs ha large (valid s (by simp))
        (valid t (List.mem_cons_of_mem _ ht))
      rcases st with h|h
      · refine ⟨t,List.mem_cons_of_mem _ ht,?_⟩
        intro u hu
        rcases List.mem_cons.mp hu with e|ut
        · exact e.symm ▸ h
        · exact dominates u ut
      · refine ⟨s,by simp,?_⟩
        intro u hu
        rcases List.mem_cons.mp hu with e|ut
        · subst u
          exact fun _ _ hx => hx
        · exact fun x ax ux => h x ax (dominates u ut x ax ux)

theorem trace_le (xs : List α) (A S : Region α) :
    cardOn xs (fun x => A x ∧ S x) ≤ cardOn xs S := by
  induction xs with
  | nil => simp [cardOn]
  | cons x t ih =>
    by_cases hs : S x
    · by_cases ha : A x <;> simp [cardOn, ha, hs] <;> omega
    · simp [cardOn, hs, ih]

theorem trace_lt (xs : List α) (A S : Region α)
    (h : ∃ x ∈ xs, S x ∧ ¬ A x) :
    cardOn xs (fun x => A x ∧ S x) < cardOn xs S := by
  induction xs with
  | nil => simp at h
  | cons x t ih =>
    obtain ⟨w,hw,sw,nw⟩ := h
    rcases List.mem_cons.mp hw with e|ht
    · subst w
      have hle := trace_le t A S
      simp only [cardOn,if_pos sw,if_neg (show ¬ (A x ∧ S x) from fun hx => nw hx.1)]
      omega
    · have hlt := ih ⟨w,ht,sw,nw⟩
      by_cases hs : S x
      · by_cases ha : A x <;> simp [cardOn,ha,hs] <;> omega
      · simpa [cardOn,hs] using hlt

/-- Exact equality between the union of the internal traces and one such trace.
    The row list covers the universe. Duplicate indices are not required. -/
theorem boundary_exact {C : Region α → Prop} (hl : Laminar C)
    (xs : List α) (allRows : ∀ x, x ∈ xs)
    {A : Region α} {k : Nat} (ha : C A) (large : 2*(k-1) < cardOn xs A)
    (ss : List (Region α)) (ne : ss ≠ [])
    (valid : ∀ S ∈ ss, Cross A S ∧ Realized C S ∧ cardOn xs S ≤ k) :
    ∃ T ∈ ss, ∀ x, (A x ∧ ∃ S ∈ ss, S x) ↔ (A x ∧ T x) := by
  have h := boundary hl xs ha large ss (by
    intro s hs
    obtain ⟨cs,rs,bs⟩ := valid s hs
    obtain ⟨w,sw,nw⟩ := cs.2
    have lt := trace_lt xs A s ⟨w,allRows w,sw,nw⟩
    exact ⟨cs,rs,by omega⟩)
  obtain ⟨t,ht,maximal⟩ := h.resolve_left ne
  refine ⟨t,ht,?_⟩
  intro x
  constructor
  · rintro ⟨ax,s,hs,sx⟩
    exact ⟨ax,maximal s hs x ax sx⟩
  · rintro ⟨ax,tx⟩
    exact ⟨ax,t,ht,tx⟩

end DolloBoundary
#print axioms DolloBoundary.boundary_exact

```

### boundary_dp.py

```python
"""Exact 1-Dollo recognition. Rows are indexed by bits 0..m-1.
solve(m, support_masks, k) returns a nested binary tree, or None for no.
Global columns of size above k remain active at every fork.
Derived from the fork criterion in LTS notes #367 and #982 (mt211211).
"""
from collections import defaultdict


def bits(u):
    while u:
        b = u & -u
        yield b
        u ^= b


def subs(x):
    v = x
    while v:
        yield v
        v = (v - 1) & x


def components(vertices, adj):
    while vertices:
        front = vertices & -vertices
        comp = front
        while front:
            b = front & -front
            front ^= b
            more = adj[b] & vertices & ~comp
            comp |= more
            front |= more
        yield comp
        vertices ^= comp


def candidates(all_rows, small, k):
    """Return a superset of the clades in any feasible binary tree."""
    limit = 2 * (k-1)
    if all_rows.bit_count() <= 2*limit:
        return set(subs(all_rows))
    adj = {b: 0 for b in bits(all_rows)}
    for s in small:
        for b in bits(s):
            adj[b] |= s ^ b
    for s in small:
        hood = s
        for b in bits(s):
            hood |= adj[b]
        if hood.bit_count() > 4*k-3:
            return set()
    boundaries = {0}
    for s in small:
        boundaries.update(subs(s))
    large = set()
    for f in boundaries:
        # A consists of F plus whole components after F has been removed.
        unions = [f]
        for h in components(all_rows ^ f, adj):
            unions += [u | h for u in unions]
        for a in unions:
            if a.bit_count() > limit:
                large.add(a)
    # The first small clade below a large one either has a large sibling,
    # or lives in a parent of size <= 2*limit. Include all its descendants.
    chunks = set()
    for a in large:
        if a.bit_count() <= 2*limit:
            chunks.add(a)
        else:
            for b in large:
                if b & a == b and 0 < (a ^ b).bit_count() <= limit:
                    chunks.add(a ^ b)
    out = large.copy()
    for x in chunks:
        out.update(y for y in subs(x) if y.bit_count() <= limit)
    return out


def passes(a, b, supports):
    for s in supports:
        if a & ~s and b & ~s:
            if (a & s and s & ~a) or (b & s and s & ~b):
                return False
    return True


def solve(m, masks, k=3, stats=None):
    if k < 2 or m < 0:
        raise ValueError("k >= 2 and m >= 0 required")
    if not m:
        return None
    full = (1 << m) - 1
    cols = set(masks)
    if any(s < 0 or s > full for s in cols):
        raise ValueError("invalid column")
    # Constants and singletons are feasible on every tree.
    cols = {s for s in cols if 1 < s.bit_count() < m}
    small = {s for s in cols if s.bit_count() <= k}
    allowed = candidates(full, small, k)
    if stats is not None:
        stats.update(states=len(allowed), masks=(1<<m)-1, informative=len(cols))
    good = {}
    by_size = defaultdict(list)
    for u in sorted(allowed, key=lambda z: (z.bit_count(), z)):
        size = u.bit_count()
        if size == 1:
            good[u] = u.bit_length() - 1
        else:
            for d in range(1, size//2+1):
                for a in by_size[d]:
                    b = u ^ a
                    if not a & ~u and b in good and passes(a,b,cols):
                        good[u] = good[a], good[b]
                        break
                if u in good:
                    break
        if u in good:
            by_size[size].append(u)
    return good.get(full)


def bounded(m, masks, k):
    """Use component decomposition when every informative column has size <= k."""
    if m <= 0:
        return None
    full = (1 << m) - 1
    masks = set(masks)
    if k < 2 or any(c < 0 or c > full or (c != full and c.bit_count() > k) for c in masks):
        raise ValueError("outside the bounded-support case")
    masks.discard(full)
    adj = {b: 0 for b in bits(full)}
    for s in masks:
        for b in bits(s):
            adj[b] |= s ^ b
    answer = None
    for part in components(full, adj):
        ids = list(bits(part))
        sub = [sum(1<<i for i,b in enumerate(ids) if b & s) for s in masks if part & s]
        r = solve(len(ids), sub, k)
        if r is None:
            return None
        def lift(t):
            return ids[t].bit_length()-1 if isinstance(t,int) else (lift(t[0]),lift(t[1]))
        answer = lift(r) if answer is None else (answer,lift(r))
    return answer


def matrix(rows, k=3):
    if not rows or any(len(r)!=len(rows[0]) for r in rows):
        return None
    if any(v not in (0,1) for row in rows for v in row):
        raise ValueError("a binary matrix is required")
    return solve(len(rows), (sum(v<<i for i,v in enumerate(c)) for c in zip(*rows)), k)

```

### crosscheck.py

```python
"""Direct clade-difference oracle. Does not use the fork test or boundary DP."""
from boundary_dp import solve, bounded, matrix
from functools import cache
from itertools import combinations
from random import Random
import json


@cache
def shapes(u):
    if u.bit_count() == 1:
        return [(u,)]
    trees = []
    a = (u-1) & u
    while a:
        b = u ^ a
        if a < b:
            for l in shapes(a):
                for r in shapes(b):
                    trees.append((u,)+l+r)
        a = (a-1) & u
    return trees


def allowed(tree):
    return {a ^ b for a in tree for b in (0,)+tree if a & b == b}


def unpack(tree):
    if isinstance(tree, int):
        return (1 << tree,)
    a,b = map(unpack, tree)
    assert not (a[0] & b[0])
    return (a[0] | b[0],)+a+b


def oracle(m):
    trees = shapes((1<<m)-1)
    ids = [0]*(1<<m)
    for i, t in enumerate(trees):
        for s in allowed(t):
            ids[s] |= 1<<i
    def match(cols):
        a = (1<<len(trees))-1
        for s in cols:
            a &= ids[s]
            if not a:
                return False
        return True
    return match


def main():
    rng = Random(7211)
    total = 0
    results = {}
    assert matrix([]) is None and matrix([[1],[]]) is None
    assert matrix([[],[],[]]) is not None
    for m in range(1,8):
        test = oracle(m)
        valid = [s for s in range((1<<m)-1) if s.bit_count()>1]
        def check(cols,k):
            expected = test(cols)
            ans = solve(m,cols,k)
            assert (ans is not None) == expected, (m,cols,k,expected)
            if ans is not None:
                tree = unpack(ans)
                assert tree[0]==(1<<m)-1 and set(cols)<=allowed(tree)
            if all(s.bit_count() <= k or s==(1<<m)-1 for s in cols):
                b = bounded(m,cols,k)
                assert (b is not None)==expected
                if b is not None:
                    assert set(cols)<=allowed(unpack(b))
            return int(expected)
        cases = yes = 0
        if m<=4:
            for n in range(len(valid)+1):
                for cols in combinations(valid,n):
                    yes += check(cols,2)
                    cases += 1
        if m==5:
            triples = [x for x in valid if x.bit_count()==3]
            for n in range(len(triples)+1):
                for cols in combinations(triples,n):
                    yes += check(cols,3)
                    cases += 1
        if m>=5:
            for _ in range(2200):
                k = rng.choice([2,3])
                source = valid
                if rng.getrandbits(1):
                    source = sorted(allowed(rng.choice(shapes((1<<m)-1))))
                cols = rng.sample(source, rng.randint(1,min(len(source),12)))
                yes += check(cols,k)
                cases += 1
        results[m] = dict(trees=len(shapes((1<<m)-1)),matrices=cases,yes=yes)
        total += cases
    # Each column has three positives, connecting all rows without any pair edges.
    # A comb in increasing order realizes each interval by one gain and at most one loss.
    extra = {}
    for m in [12,24,48,80]:
        cols = [7<<i for i in range(m-2)]
        stats = {}
        ans = solve(m,cols,3,stats)
        assert ans is not None and set(cols)<=allowed(unpack(ans))
        extra[m] = stats
    # Same small-column parameter with arbitrarily many support components.
    assert bounded(30,[7<<i for i in range(0,30,3)],3) is not None
    # A large star violates the closed-neighborhood bound.
    assert solve(12,[1 | (1<<i) for i in range(1,12)],2) is None
    print(json.dumps(dict(oracle=results,matrices=total,sliding_triples=extra),indent=2))


if __name__=="__main__":
    main()

```

### stress.py

```python
"""Exercise large-clade pruning for k=3,4 against unrestricted subset recursion."""
from boundary_dp import solve, passes, subs, bounded, candidates
from crosscheck import allowed, unpack
from random import Random
import json


def baseline(m,cols):
    good = set()
    for u in range(1,1<<m):
        if u.bit_count()==1:
            good.add(u)
            continue
        # Choose one representative from each unordered bipartition.
        for a in subs(u^(u&-u)):
            if a in good and (u^a) in good and passes(a,u^a,cols):
                good.add(u)
                break
    return (1<<m)-1 in good


def main():
    rng = Random(601248)
    tally = []
    for k,m,num in [(3,9,400),(3,10,200),(3,11,90),(4,13,26)]:
        count = reduced = 0
        for i in range(num):
            pool = list(range(m))
            rng.shuffle(pool)
            cols = [sum(1<<v for v in pool[a:a+k]) for a in range(m-k+1)]
            if i%3==0:
                cols = [s for s in cols if rng.random()<0.75]
            if i%4==1:
                cols += [sum(1<<v for v in rng.sample(pool,k)) for _ in range(3)]
            if i%4==2:
                cols += [rng.randrange(1,1<<m) for _ in range(4)]
            if i%4==3:
                cols += [sum(1<<b for b in pool[2:-1]),sum(1<<b for b in pool[4:])]
            ok = baseline(m,cols)
            stats={}
            result=solve(m,cols,k,stats)
            assert ok==(result is not None)
            if result is not None:
                assert set(cols)<=allowed(unpack(result))
            if max((c.bit_count() for c in cols),default=0)<=k:
                witness = bounded(m,cols,k)
                assert ok==(witness is not None)
            count+=int(ok)
            reduced+=int(stats['states']<stats['masks'])
        tally.append(dict(k=k,m=m,tests=num,yes=count,pruned=reduced))
    print(json.dumps(tally,indent=2))


if __name__=='__main__':
    main()

```
