import CompactInput
import Guarded

/-!
Reconstruct the predictors and preconditioners for the two-tube example.
The input adapter checks the times, the interpolation degrees and the
layout of two.wit. The coefficients are computed here on a dyadic grid.
Demo.lean checks the resulting polynomials with exact integer arithmetic.
-/

namespace Two
noncomputable section
set_option maxRecDepth 8192
set_option maxHeartbeats 8000000
set_option exponentiation.threshold 300

namespace Rebuild
def input : List Int := by_elab
  let ctx ← readThe Lean.Core.Context
  let dir := (System.FilePath.mk ctx.fileName).parent.getD "."
  let data ← IO.FS.readFile (dir / "two.wit")
  let some nums := CompactInput.decode data
    | throwError "expected the original two-tube compact witness"
  return Lean.toExpr nums

-- Integer pairs represent complex numbers with common denominator D.
structure Node where
  x : Gauss
  y : Gauss
  r : ℤ

structure Mat where
  a : Gauss
  b : Gauss
  c : Gauss
  e : Gauss

def sm (k : ℤ) (z : Gauss) : Gauss := ⟨k*z.x,k*z.y⟩
def minus (x y : Gauss) := x.add y.neg
def down (z : Gauss) (n : ℤ) : Gauss := ⟨z.x/n,z.y/n⟩
def ii (z : Gauss) : Gauss := ⟨-z.y,z.x⟩
def quotient (z u : Gauss) : Gauss :=
  down (sm D (z.mul ⟨u.x,-u.y⟩)) (u.x*u.x+u.y*u.y)

-- Invert the Jacobian for this homotopy on the dyadic grid.
def invJ (x y : Gauss) : Mat :=
  let det := minus (down (sm 4 (x.mul y)) D) ⟨0,D/4⟩
  ⟨quotient (sm 2 y) det, quotient ⟨-(D/2),0⟩ det,
   quotient ⟨0,-(D/2)⟩ det, quotient (sm 2 x) det⟩

-- Half-step tangent and cubic Hermite interpolation.
def slope (a b : Gauss) := down (a.add (ii b)) 32
def herm (x y s t : Gauss) : P :=
  let delta := minus y x
  [x, s, minus (sm 3 delta) ((sm 2 s).add t), minus (s.add t) (sm 2 delta)]
def half (x y s t : Gauss) : Gauss :=
  down ((sm 4 (x.add y)).add (minus s t)) 8

-- Interpolate at zero, one half and one.
def quad (a m b : Gauss) : P :=
  [a, minus (sm 4 m) ((sm 3 a).add b), sm 2 (minus (a.add b) (sm 2 m))]
def tube (u v : Node) (r : ℤ) : Cert :=
  let l := invJ u.x u.y
  let h := invJ v.x v.y
  let sx := slope l.a l.c
  let sy := slope l.b l.e
  let tx := slope h.a h.c
  let ty := slope h.b h.e
  let m := invJ (half u.x v.x sx tx) (half u.y v.y sy ty)
  ⟨herm u.x v.x sx tx, herm u.y v.y sy ty,
    quad l.a m.a h.a, quad l.b m.b h.b, quad l.c m.c h.c, quad l.e m.e h.e, r⟩
def point (p : Node) : Cert :=
  let a := invJ p.x p.y
  ⟨[p.x],[p.y],[a.a],[a.b],[a.c],[a.e],p.r⟩

-- The two radius records separate three blocks of five node entries.
def nodeAt (k : Nat) : Node :=
  ⟨⟨input[k]!, input[k+1]!⟩, ⟨input[k+2]!, input[k+3]!⟩, input[k+4]!⟩

def node0 := nodeAt 0
def node1 := nodeAt 6
def node2 := nodeAt 12
def radius0 := input[5]!
def radius1 := input[11]!

end Rebuild
open Rebuild
def left := tube node0 node1 radius0
def right := tube node1 node2 radius1
def mid := point node1
def last := point node2

end
end Two
