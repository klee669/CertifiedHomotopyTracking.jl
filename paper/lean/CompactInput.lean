import Lean

/- Decode only the archived two.wit layout. This is an input adapter, not
   a proof rule. It emits integer literals for the nodes and radii only. -/
namespace CompactInput

private def hex (s : String) : Option Nat := do
  guard (!s.isEmpty)
  let mut n := 0
  for c in s.toList do
    let x := c.toNat
    if 48 ≤ x && x ≤ 57 then n := 16*n + (x-48)
    else if 97 ≤ x && x ≤ 102 then n := 16*n + (x-87)
    else return ← none
  return n

-- The real and imaginary parts in this archive are exact nonnegative
-- dyadics. FLINT prints both the mantissa and exponent in hexadecimal.
private def part (s : String) : Option Int := do
  let [m,e,"0","0"] := s.splitOn " " | none
  let k ← if e == "0" then some 0 else do
    guard (e.startsWith "-")
    hex (e.drop 1).toString
  guard (k ≤ 272)
  return Int.ofNat ((← hex m) * 2^(272-k))

-- Both radii have exponent -8 in decimal. Recover the nearest binary64
-- using exact integers and ties-to-even, checking the two binades used.
private def radius (s : String) : Option Int := do
  let [num,"8"] := s.splitOn "e-" | none
  let [a,b] := num.splitOn "." | none
  let n ← (a ++ b).toNat?
  let d := 10^(b.length + 8)
  let k := if n * 2^26 < d then 79 else 78
  let u := n * 2^k
  let m := u / d
  let r := 2 * (u % d)
  guard (2^52 ≤ m && m < 2^53)
  let rounded := if r > d || (r == d && m % 2 == 1) then m+1 else m
  return Int.ofNat (rounded * 2^(272-k))

private def node (s num den : String) : Option (List Int) := do
  let [n,d,r,z] := s.splitOn "\t" | none
  guard (n == num && d == den)
  let [x,y] := z.splitOn ";" | none
  let [a,b] := x.splitOn "|" | none
  let [c,e] := y.splitOn "|" | none
  return [← part a, ← part b, ← part c, ← part e, ← radius r]

private def tube (s : String) : Option Int := do
  let ["2","0",rs,""] := s.splitOn "\t" | none
  let [x,y] := rs.splitOn "," | none
  guard (x == y)
  radius x

def decode (s : String) : Option (List Int) := do
  let ["2",a,l,b,r,c] := s.trimAsciiEnd.toString.splitOn "\n" | none
  return (← node a "0" "1") ++ [← tube l] ++ (← node b "1" "2") ++
    [← tube r] ++ (← node c "1" "1")

end CompactInput
