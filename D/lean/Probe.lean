import Mathlib

open Real

/-- Probe 1: the one-plaquette extreme-eigenvalue comparisons of Theorem 3 (paper D), in c = cos(θ/2), s = sin(θ/2). -/
theorem probe_min (s : ℝ) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) :
    3 * (1 - 2 * s ^ 2) + 1 + 2 * s ≥ 0 := by nlinarith

theorem probe_max (c : ℝ) (hc0 : 0 ≤ c) (hc1 : c ≤ 1) :
    1 + 2 * c - 3 * (2 * c ^ 2 - 1) ≥ 0 := by nlinarith

/-- Probe 2: the vertex identity (Lemma Vx of paper D) for d = 4, written with 8 vectors in ℝ³
   as EuclideanSpace; here in coordinates-free inner-product form. -/
theorem probe_vertex {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (p0 m0 p1 m1 p2 m2 p3 m3 : E) :
    let T := ‖p0‖^2 + ‖m0‖^2 + ‖p1‖^2 + ‖m1‖^2 + ‖p2‖^2 + ‖m2‖^2 + ‖p3‖^2 + ‖m3‖^2
    let g : E → E → ℝ := fun a b => ‖a‖^2 + ‖b‖^2 - inner ℝ a b
    let F := (g p0 p1 + g p0 m1 + g m0 p1 + g m0 m1) + (g p0 p2 + g p0 m2 + g m0 p2 + g m0 m2)
           + (g p0 p3 + g p0 m3 + g m0 p3 + g m0 m3) + (g p1 p2 + g p1 m2 + g m1 p2 + g m1 m2)
           + (g p1 p3 + g p1 m3 + g m1 p3 + g m1 m3) + (g p2 p3 + g p2 m3 + g m2 p3 + g m2 m3)
    let D := (1/2 : ℝ) * ‖p0 + m0 + p1 + m1 + p2 + m2 + p3 + m3‖^2
           + (1/2 : ℝ) * (‖p0 - m0‖^2 + ‖p1 - m1‖^2 + ‖p2 - m2‖^2 + ‖p3 - m3‖^2)
    F = 7 * T - D := by
  intro T g F D
  simp only [T, g, F, D]
  simp only [← real_inner_self_eq_norm_sq, inner_add_left, inner_add_right, inner_sub_left,
    inner_sub_right, real_inner_comm]
  ring

#print axioms probe_vertex
#print axioms probe_min
