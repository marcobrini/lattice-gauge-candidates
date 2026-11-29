import Mathlib

/-! Probe for paper B, Table 1: the 32 squares of Σ₃₂ (planes μν with 1-based axes) and
    the counts F = 32, E = 64, V = 33, every edge in exactly two faces, χ = 1. Kernel `decide`. -/

abbrev V4 := Int × Int × Int × Int

def e (i : Nat) : V4 :=
  match i with
  | 1 => (1,0,0,0) | 2 => (0,1,0,0) | 3 => (0,0,1,0) | _ => (0,0,0,1)

def add (a b : V4) : V4 := (a.1+b.1, a.2.1+b.2.1, a.2.2.1+b.2.2.1, a.2.2.2+b.2.2.2)

def squares : List (V4 × Nat × Nat) :=
  [((1,0,0,0),1,2),((2,0,0,0),1,2),((2,0,2,0),1,2),((1,0,1,1),1,2),
   ((1,0,1,0),1,3),((1,0,0,0),1,3),((1,0,1,1),1,3),((1,1,0,1),1,3),
   ((2,0,0,1),1,3),((2,0,1,1),1,3),((2,1,0,1),1,3),((2,1,1,1),1,3),
   ((1,1,0,0),1,4),((2,1,0,0),1,4),((2,0,0,0),1,4),((2,1,2,0),1,4),((2,0,2,0),1,4),((1,0,2,0),1,4),
   ((3,0,0,0),2,3),((3,0,1,0),2,3),((2,0,1,0),2,3),((1,0,0,0),2,3),
   ((2,0,1,0),2,4),((1,0,1,0),2,4),
   ((3,1,0,0),3,4),((3,0,0,0),3,4),((3,1,1,0),3,4),((3,0,1,0),3,4),
   ((2,1,1,0),3,4),((1,0,1,0),3,4),((2,0,0,0),3,4),((1,1,0,0),3,4)]

def corners (s : V4 × Nat × Nat) : List V4 :=
  let (x, m, n) := s
  [x, add x (e m), add (add x (e m)) (e n), add x (e n)]

def edgeKey (a b : V4) : V4 × V4 := if a ≤ b then (a, b) else (b, a)

def edgesOf (s : V4 × Nat × Nat) : List (V4 × V4) :=
  match corners s with
  | [a,b,c,d] => [edgeKey a b, edgeKey b c, edgeKey c d, edgeKey d a]
  | _ => []

def allEdges : List (V4 × V4) := (squares.flatMap edgesOf)
def verts : List V4 := (squares.flatMap corners).dedup

theorem faces_distinct : squares.Nodup := by decide
theorem F32 : squares.length = 32 := by decide
set_option maxRecDepth 200000 in
theorem E64 : allEdges.dedup.length = 64 := by decide +kernel
set_option maxRecDepth 200000 in
theorem V33 : verts.length = 33 := by decide +kernel
set_option maxRecDepth 200000 in
theorem each_edge_two_faces : ∀ k ∈ allEdges.dedup, allEdges.count k = 2 := by decide +kernel
theorem euler_char_one : (33 : Int) - 64 + 32 = 1 := by norm_num

#print axioms each_edge_two_faces
#print axioms E64
#print axioms V33
