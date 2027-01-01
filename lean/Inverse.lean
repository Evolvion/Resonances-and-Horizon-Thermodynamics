import Std

/-! Division-free algebra from the finite-order inverses in Sections 11 and 12.
The spectral and geometric inputs are hypotheses. No analytic result is imported. -/
namespace PhotonSphere
open Lean.Grind
variable {R : Type}

/-- Two distinct squared overtone labels determine both real coefficients (72). -/
theorem twoOvertones [Field R] (x y a b c d : R) (hne : x ≠ y)
    (hx : a + b*x = c + d*x) (hy : a + b*y = c + d*y) :
    a = c ∧ b = d := by
  grind

/-- Eliminate C₀ and K in (75). Here z = N², q = √u, w = Ω² and m = B. -/
theorem quarticProduct [CommRing R] (r t z q y u w m δ C₀ Cs K Ks : R)
    (hδ : w*m^2 = u*δ)
    (hC : C₀ = Cs - 10*δ) (hK : K = Ks + 8*δ)
    (hY : 16*q*y = -r*t + 2*C₀ + 6*K - 2*r + 8*z*(r^2-C₀)) :
    (28 + 80*z)*(w*m^2) =
      u*(16*q*y + r*(t+2) - 2*Cs - 6*Ks - 8*z*(r^2-Cs)) := by
  rw [hδ, hY, hC, hK]
  grind

/-- Recover both the peak and the squared product in (96).
    Here s,t denote the barred coefficients, w = Ω² and p = √p_c. -/
theorem cubicProduct [CommRing R] [NoNatZeroDivisors R] (s t c a w u p v m B : R)
    (hs : 4*s = 8*c*a - 5*a^2) (ht : 4*t = 8*c*a - 7*a^2)
    (ha : u*a = 8*w*p) (hv : v = c*p) (hm : m^2 = v^2 - p^2) (hB : B = 4*m) :
    u*(7*s - 5*t) = 32*w*v ∧
    u^2*((7*s - 5*t)^2 - 32*(s-t)) = 64*w^2*B^2 := by
  have hZ : 7*s - 5*t = 4*c*a := by
    clear ha hv hm hB
    grind
  have hd : 2*(s-t) = a^2 := by
    clear ha hv hm hB
    grind
  clear hs ht
  grind

end PhotonSphere
