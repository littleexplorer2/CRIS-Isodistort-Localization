import Std

/- Core algebra, independent of data tables. No external axioms or admitted proofs.
   Rationals with a common positive denominator are represented by their numerators.
   A group action is specified by its laws, not by a particular matrix library. -/
namespace CrystalMethods

structure Action (G V : Type) where
  mul : G → G → G
  inv : G → G
  one : G
  act : G → V → V
  comp : ∀ g h v, act (mul g h) v = act g (act h v)
  unit : ∀ v, act one v = v
  left : ∀ g v, act (inv g) (act g v) = v
  right : ∀ g v, act g (act (inv g) v) = v

variable {G V W : Type}

def Fixes (A : Action G V) (g : G) (v : V) : Prop := A.act g v = v

theorem stabilizer (A : Action G V) (v : V) :
    Fixes A A.one v ∧ (∀ g h, Fixes A g v → Fixes A h v → Fixes A (A.mul g h) v) ∧
    (∀ g, Fixes A g v → Fixes A (A.inv g) v) := by
  refine ⟨A.unit v, ?_, ?_⟩
  · intro g h hg hh
    unfold Fixes at *
    rw [A.comp, hh, hg]
  · intro g hg
    have e := A.left g v
    rw [show A.act g v = v from hg] at e
    exact e

theorem directSum (A : Action G V) (B : Action G W) (g : G) (v : V) (w : W) :
    (A.act g v, B.act g w) = (v, w) ↔ Fixes A g v ∧ Fixes B g w := by
  simp [Fixes]

theorem sameDomain (A : Action G V) (v : V) (g h : G) :
    A.act g v = A.act h v ↔ Fixes A (A.mul (A.inv h) g) v := by
  unfold Fixes
  rw [A.comp]
  constructor
  · intro e
    rw [e, A.left]
  · intro e
    have p := congrArg (A.act h) e
    rw [A.right] at p
    exact p

theorem conjugate (A : Action G V) (g h : G) (v : V) :
    Fixes A (A.mul (A.mul g h) (A.inv g)) (A.act g v) ↔ Fixes A h v := by
  unfold Fixes
  rw [A.comp, A.left, A.comp]
  constructor
  · intro e
    have p := congrArg (A.act (A.inv g)) e
    rwa [A.left, A.left] at p
  · intro e
    rw [e]

def FixedBy (A : Action G V) (H : G → Prop) (v : V) := ∀ g, H g → Fixes A g v

theorem exactNecessary (A : Action G V) (H : G → Prop) (v : V)
    (exactH : ∀ g, H g ↔ Fixes A g v) (g : G)
    (allFixed : ∀ w, FixedBy A H w → Fixes A g w) : H g :=
  (exactH g).mpr (allFixed v (fun h hh => (exactH h).mp hh))

theorem projection (A : Action G V) (H : G → Prop) (P : V → V)
    (invariant : ∀ v, FixedBy A H (P v)) (identity : ∀ v, FixedBy A H v → P v = v)
    (v : V) : P (P v) = P v ∧ (P v = v ↔ FixedBy A H v) := by
  refine ⟨identity _ (invariant v), ?_, identity v⟩
  intro h
  have hv := invariant v
  rwa [h] at hv

structure Vec where
  x : Int
  y : Int
  z : Int

def dot (a b : Vec) : Int := a.x*b.x + a.y*b.y + a.z*b.z
def add (a b : Vec) : Vec := ⟨a.x+b.x, a.y+b.y, a.z+b.z⟩
def scale (n : Int) (a : Vec) : Vec := ⟨n*a.x, n*a.y, n*a.z⟩
def image (a b c x : Vec) := add (add (scale x.x a) (scale x.y b)) (scale x.z c)
def pull (a b c k : Vec) : Vec := ⟨dot k a, dot k b, dot k c⟩

theorem additive (k a b : Vec) : dot k (add a b) = dot k a + dot k b := by
  simp only [dot, add, Int.mul_add]
  omega

theorem scaled (k a : Vec) (n : Int) : dot k (scale n a) = n * dot k a := by
  simp only [dot, scale, Int.mul_add, Int.mul_left_comm n]

theorem duality (a b c x k : Vec) : dot k (image a b c x) = dot x (pull a b c k) := by
  simp only [image, additive, scaled]
  rfl

theorem dividesMultiple {d b : Int} (h : d ∣ b) (n : Int) : d ∣ n*b := by
  obtain ⟨c,hc⟩ := h
  exact ⟨n*c, by rw [hc, Int.mul_left_comm]⟩

theorem annihilator (a b c k : Vec) (d : Int) :
    (∀ x, d ∣ dot k (image a b c x)) ↔ (d ∣ dot k a ∧ d ∣ dot k b ∧ d ∣ dot k c) := by
  constructor
  · intro h
    simp only [duality] at h
    exact ⟨by simpa [dot,pull] using h ⟨1,0,0⟩,
           by simpa [dot,pull] using h ⟨0,1,0⟩,
           by simpa [dot,pull] using h ⟨0,0,1⟩⟩
  · rintro ⟨ha,hb,hc⟩ x
    rw [duality]
    exact Int.dvd_add (Int.dvd_add (dividesMultiple ha x.x)
      (dividesMultiple hb x.y)) (dividesMultiple hc x.z)

theorem harmonic (k t : Vec) (d n : Int) (h : d ∣ dot k t) : d ∣ dot (scale n k) t := by
  have symm (u v : Vec) : dot u v = dot v u := by simp [dot, Int.mul_comm]
  rw [symm, scaled, symm t k]
  exact dividesMultiple h n

theorem intersection (a b t : Vec) (d : Int) (ha : d ∣ dot a t) (hb : d ∣ dot b t) :
    d ∣ dot (add a b) t := by
  have symm (u v : Vec) : dot u v = dot v u := by simp [dot, Int.mul_comm]
  rw [symm, additive, symm t a, symm t b]
  exact Int.dvd_add ha hb

theorem uniqueMinimum {X : Type} (cost : X → Int) (x : X) (penalty : X → Int)
    (expand : ∀ y, cost y = cost x + penalty y)
    (nonneg : ∀ y, 0 ≤ penalty y) (fullRank : ∀ y, penalty y = 0 → y = x) :
    ∀ y, cost x ≤ cost y ∧ (cost y = cost x → y = x) := by
  intro y
  have e := expand y
  have h := nonneg y
  exact ⟨by omega, fun eq => fullRank y (by omega)⟩

/- An extension written in section coordinates has product
   (g,x)(h,y) = (gh, x + g*y + c(g,h)) in the translation quotient.
   The criterion concerns closure. Group laws for the extension and
   invariance of the chosen sublattice are separate hypotheses. -/
theorem liftClosure (mul : G → G → G) (plus : V → V → V)
    (rho : G → V → V) (c : G → G → V) (u : G → V) :
    (∀ g h x y, x = u g → y = u h →
      plus (plus x (rho g y)) (c g h) = u (mul g h)) ↔
    (∀ g h, plus (plus (u g) (rho g (u h))) (c g h) = u (mul g h)) := by
  constructor
  · intro closed g h
    exact closed g h _ _ rfl rfl
  · rintro law g h x y rfl rfl
    exact law g h

/- A field on an orbit is determined by its representative. Independence
   of transporter choice is precisely invariance under the stabilizer. -/
theorem orbitExtension (A : Action G V) (B : Action G W) (sameOne : A.one = B.one)
    (compatible : ∀ g h, A.mul (A.inv h) g = B.mul (B.inv h) g) (v : V) (w : W) :
    (∀ g h, A.act g v = A.act h v → B.act g w = B.act h w) ↔
    (∀ g, Fixes A g v → Fixes B g w) := by
  constructor
  · intro well g fixed
    have hw := well g A.one (by rw [A.unit]; exact fixed)
    rw [sameOne, B.unit] at hw
    exact hw
  · intro fixed g h same
    apply (sameDomain B w g h).mpr
    rw [← compatible g h]
    exact fixed _ ((sameDomain A v g h).mp same)

/- With denominator 2d, a half-period is its own additive inverse
   modulo 2d, and two such phases compose to the identity. -/
theorem halfPeriod (a b d : Int) (ha : 2*d ∣ a-d) (hb : 2*d ∣ b-d) :
    2*d ∣ a+b ∧ 2*d ∣ -a-d := by
  obtain ⟨m,hm⟩ := ha
  obtain ⟨n,hn⟩ := hb
  constructor
  · exact ⟨m+n+1, by simp only [Int.mul_add, Int.mul_one]; omega⟩
  · exact ⟨-m-1, by simp only [Int.mul_sub, Int.mul_neg, Int.mul_one]; omega⟩

/- Exact normal equations in an integer-scaled Euclidean frame. -/
theorem squaredResidual (r z : Vec) (orth : dot r z = 0) :
    dot (add r z) (add r z) = dot r r + dot z z := by
  have symm (u v : Vec) : dot u v = dot v u := by simp [dot, Int.mul_comm]
  rw [additive, symm (add r z) r, symm (add r z) z, additive, additive,
      symm z r, orth, Int.add_zero, Int.zero_add]

#print axioms liftClosure
#print axioms orbitExtension
#print axioms halfPeriod
#print axioms squaredResidual
#print axioms additive
#print axioms scaled
#print axioms dividesMultiple
#print axioms stabilizer
#print axioms directSum
#print axioms sameDomain
#print axioms conjugate
#print axioms exactNecessary
#print axioms projection
#print axioms duality
#print axioms annihilator
#print axioms harmonic
#print axioms intersection
#print axioms uniqueMinimum
end CrystalMethods
