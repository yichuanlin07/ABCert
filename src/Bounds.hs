-- | Exact integer inertia tensors, eigenvalue brackets, and interval-matrix upper bounds (Equations (1), (5), (S4)--(S9)).
module Bounds
  ( Rows, Bracket, Bounds, dot, inertia, brackets, eligible, lower, scale, ticks
  , propose, prepare, moments, total, cellQuadratic, proves, ceilingTicks
  ) where

import Data.List (group, maximumBy, sortOn, transpose)
import Data.Maybe (isNothing)
import Data.Ord (comparing)
import Data.Ratio ((%), denominator, numerator)

type Rows = [[Integer]]
type Bracket = (Integer, Integer)

-- | Fixed-point eigenvalue bisection scale (2^64) and relative-error reporting grid resolution (10^12).
scale, ticks :: Integer
scale = 2 ^ (64 :: Int)
ticks = 1000000000000

indices :: [Int]
indices = [0, 1, 2]

-- | Computes the integer inner product of two equal-length vectors.
dot :: [Integer] -> [Integer] -> Integer
dot x y = sum (zipWith (*) x y)

square :: Integer -> Integer
square x = x * x

matrix :: (Int -> Int -> Integer) -> Rows
matrix entry = [[a,b,c],[b,d,e],[c,e,f]]
  where
    a = entry 0 0
    b = entry 0 1
    c = entry 0 2
    d = entry 1 1
    e = entry 1 2
    f = entry 2 2

det :: Rows -> Integer
det [[a,b,c],[_,d,e],[_,_,f]] = a*(d*f-e*e) + b*(c*e-b*f) + c*(b*e-c*d)
det _ = error "Expected a 3 by 3 matrix"

positive :: Int -> Int -> (Int -> Int -> Integer) -> Bool
positive i j entry = a > 0 && (i == j || a * entry k k > square (entry i k))
                     && (j-i < 2 || det (matrix entry) > 0)
  where
    a = entry i i
    k = i + 1

-- | Computes the scaled integer inertia tensor and mass-centered coordinate offsets in half-step units (Equation (S5)).
inertia :: [Integer] -> Rows -> (Rows, Rows)
inertia mass grid = (matrix moment, offsets)
  where
    weight = sum mass
    sums = map (dot mass) (transpose grid)
    offsets = [zipWith (-) (map (weight *) row) sums | row <- grid]
    weighted = transpose (zipWith (\m -> map (m *)) mass grid)
    columns = transpose offsets
    second = matrix (\i j -> dot (weighted !! i) (columns !! j))
    trace = sum [second !! i !! i | i <- indices]
    moment i j = (if i == j then trace else 0) - second !! i !! j

bisect :: (Integer -> Bool) -> Integer -> Integer -> Bracket
bisect passes lo hi
  | hi-lo <= 1 = (lo, hi)
  | passes mid = bisect passes lo mid
  | otherwise = bisect passes mid hi
  where mid = (hi + lo) `div` 2

-- | Encloses all three ordered eigenvalues of a 3x3 symmetric integer tensor on the 2^64 grid using Descartes' rule of signs (Section S2).
brackets :: Rows -> [Bracket]
brackets tensor = [bisect ((> j) . below) 0 (trace + 1) | j <- indices]
  where
    scaled = map (map (* scale)) tensor
    at i j = scaled !! i !! j
    trace = sum [at i i | i <- indices]
    pair = sum [at i i * at j j - square (at i j) | i <- indices, j <- indices, i < j]
    constant = det scaled
    below x = length (group (map signum (filter (/= 0) [1,t,p,c]))) - 1
      where
        t = trace - 3*x
        p = pair - x*(trace+t)
        c = constant - x*(pair - x*(trace-x))

-- | Checks whether the smallest-to-largest moment bracket ratio strictly exceeds 10^-9.
eligible :: [Bracket] -> Bool
eligible [(a,_),_,(_,b)] = a * 1000000000 > b
eligible _ = False

-- | Computes a verified rational lower limit on relative error from reference and trial moment brackets (Equation (S10)).
lower :: Bracket -> Bracket -> Integer -> Rational
lower (a,b) (c,d) n = maximum [0, c % (b*n*n) - 1, 1 - d % (a*n*n)]

valid :: [Integer] -> Rows -> Bool
valid mass grid = length mass >= 2 && length mass == length grid
                  && all (> 0) mass && all ((== 3) . length) grid

-- | Uses 36 floating-point Jacobi rotations to propose three integer-scaled trial principal directions ordered by moment.
propose :: [Integer] -> Rows -> Either String Rows
propose mass grid
  | not (valid mass grid) = Left "Invalid masses or dimensions"
  | any (any (\x -> isNaN x || isInfinite x)) (tensor ++ axes) = Left "Moment too large to propose directions"
  | otherwise = Right [map (round . (* 1e12)) (axes !! i) | i <- order]
  where
    tensor = map (map fromInteger) (fst (inertia mass grid)) :: [[Double]]
    (reduced, axes) = jacobi (36 :: Int) tensor [[1,0,0],[0,1,0],[0,0,1]]
    order = sortOn (\i -> reduced !! i !! i) indices
    jacobi n a basis
      | n == 0 || pivot == 0 = (a, basis)
      | otherwise = jacobi (n-1) next (rotate basis)
      where
        (p,q) = maximumBy (comparing (\(i,j) -> abs (a !! i !! j))) [(0,1),(0,2),(1,2)]
        pivot = a !! p !! q
        angle = atan2 (2*pivot) (a !! q !! q - a !! p !! p) / 2
        c = cos angle
        s = sin angle
        rotate rows = [row i | i <- indices]
          where
            mix u v = zipWith (\x y -> u*x + v*y) (rows !! p) (rows !! q)
            row i | i == p = mix c (-s)
                  | i == q = mix s c
                  | otherwise = rows !! i
        rotated = transpose (rotate (transpose (rotate a)))
        next = [[if (i,j) == (p,q) || (i,j) == (q,p) then 0 else rotated !! i !! j
                | j <- indices] | i <- indices]

data Bounds = Bounds
  { total :: Integer
  , moments :: [Bracket]
  , cellQuadratic :: Maybe Integer
  , gram :: Rows
  , projected :: Rows
  , linear :: Rows
  }

-- | Precomputes reference brackets, basis Gram matrix, projected tensor, and linear variation matrix for file- or cell-centered bounds (Equations (S7)--(S9)).
prepare :: [Integer] -> Rows -> Rows -> Bool -> Either String Bounds
prepare mass grid basis truncation
  | not (valid mass grid && length basis == 3 && all ((== 3) . length) basis) = Left "Invalid masses or dimensions"
  | not (positive 0 2 inner) = Left "The basis must have full rank"
  | otherwise = Right (Bounds weight (brackets reference) quadratic metric (matrix project) (matrix variation))
  where
    weight = sum mass
    inner j k = dot (basis !! j) (basis !! k)
    metric = matrix inner
    file@(reference, _) = inertia mass grid
    center x = x + signum x
    radius x = if truncation && x == 0 then 2 else 1
    widths = map (map radius) grid
    (tensor, offsets) = if truncation then inertia mass (map (map center) grid) else file
    quadratic
      | truncation = Just (weight * dot mass [dot w w | w <- widths])
      | otherwise = Nothing
    transformed = [map (dot row) tensor | row <- basis]
    project j k = dot (basis !! j) (transformed !! k)
    atoms = [(p, map (dot p) basis, w) | (p,w) <- zip offsets widths]
    variation j k = dot mass (map contribution atoms)
      where
        contribution (p, components, w) = dot w (zipWith3 term p (basis !! j) (basis !! k))
          where term x u v = abs (2*x*(metric !! j !! k) - components !! j * v - components !! k * u)

-- | Tests whether singular-value or projected Sylvester minor conditions certify a given relative error tolerance for one axis (Equations (S4), (S8)--(S9)).
proves :: Bounds -> Int -> Rational -> Rational -> Bool
proves bounds axis radius tolerance
  | axis < 0 || axis > 2 || low <= 0 || radius < 0 || tolerance < 0 = False
  | not uniform && radius /= 1 = False
  | uniform && allowance >= delta && square (allowance - delta) >= threshold = True
  | otherwise = test True && (skipLower || test False)
  where
    (low,high) = moments bounds !! axis
    (r,s) = (numerator radius, denominator radius)
    (num,den) = (numerator tolerance, denominator tolerance)
    uniform = isNothing (cellQuadratic bounds)
    quadratic = scale * maybe (3 * square (total bounds * r)) id (cellQuadratic bounds)
    divisor = low * s*s
    delta = den * quadratic
    allowance = num * divisor
    threshold = 4 * delta * divisor * den
    skipLower = num >= den || (uniform && quadratic <= divisor && square (allowance + delta) >= threshold)
    test upper = if upper then positive 0 axis entry else positive axis 2 entry
      where
        coefficient = if upper then (den+num)*divisor - delta else (den-num)*high*s*s
        entry j k = signed - den*scale*r*s*(linear bounds !! j !! k)
          where
            margin = coefficient * (gram bounds !! j !! k) - den*scale*s*s*(projected bounds !! j !! k)
            signed | j /= k = -abs margin
                   | upper = margin
                   | otherwise = -margin

-- | Finds the smallest provable upper bound on the 10^12 relative-error tick grid by doubling search and bisection.
ceilingTicks :: Bounds -> Int -> Rational -> Either String Integer
ceilingTicks bounds axis radius
  | axis < 0 || axis > 2 || fst (moments bounds !! axis) <= 0 = Left "A positive reference moment is required"
  | radius < 0 || (cell && radius /= 1) = Left "Invalid radius for this cell"
  | cell && not (positive 0 axis limit) = Left "Cannot certify convergence with this basis"
  | otherwise = Right (search 0 (ticks `div` 10000))
  where
    cell = not (isNothing (cellQuadratic bounds))
    limit i j = let x = gram bounds !! i !! j in if i == j then x else -abs x
    passes x = proves bounds axis radius (x % ticks)
    search lo hi | passes hi = snd (bisect passes lo hi)
                 | otherwise = search hi (2*hi)
