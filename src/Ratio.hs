-- | Direct-rounding error bounds for single-substitution isotopologue constant ratios (Equations (9), (S14)--(S15)).
module Ratio (certificate) where

import Bounds (Rows, brackets, dot, eligible, inertia, propose, scale, ticks)
import Data.Ratio ((%), denominator, numerator)
import Wire (Input(..), J(..), inputJSON, ppm, rowsJSON, version)

data Axis = Axis
  { coefficients :: [Integer]
  , divisor :: Integer
  , remainder :: Maybe Rational
  , independent :: Rational
  }

square :: Num a => a -> a
square x = x * x

sqrtUp :: Integer -> Integer
sqrtUp 0 = 0
sqrtUp n = 1 + root (n - 1)
  where
    root 0 = 0
    root x = let y = 2 * root (x `div` 4)
             in if square (y + 1) <= x then y + 1 else y

linear :: [Integer] -> Rows -> Rows -> Either String [Axis]
linear weights points basis
  | length basis /= 3 || any (\u -> length u /= 3 || all (== 0) u) basis =
      Left "Supply three nonzero integer directions."
  | not (eligible intervals) = Left "Ratio calculation requires three positive, eligible file moments."
  | otherwise = Right (zipWith axis [0..] basis)
  where
    (tensor, offsets) = inertia weights points
    intervals = brackets tensor
    bounds = [(lo % scale, hi % scale) | (lo, hi) <- intervals]
    q = 3 * square (sum weights)
    variation hi = q + 2 * sqrtUp (q * ceiling hi)
    eta = variation (snd (bounds !! 2))
    axis j u = Axis terms den residualBound (fromInteger (variation hi) / lo)
      where
        (lo, hi) = bounds !! j
        norm = dot u u
        image = map (dot u) tensor
        den = dot image u
        rayleigh = den % norm
        terms = [2 * m * (x * norm - projection * y) |
                 (m, row) <- zip weights offsets, let projection = dot row u, (x, y) <- zip row u]
        gap = minimum [if k < j then rayleigh - b else a - rayleigh |
                       (k, (a, b)) <- zip [0..] bounds, k /= j] - fromInteger (2 * eta)
        deviation = max (abs (rayleigh - lo)) (abs (rayleigh - hi))
        residual = sqrtUp (ceiling (dot image image % norm - square rayleigh)) + eta
        slope = sum (map abs terms) % den
        residualBound
          | gap <= 0 = Nothing
          | otherwise = Just ((fromInteger (square residual) / gap + fromInteger q
                               + deviation * (1 + slope)) / lo)

joint :: Axis -> Axis -> Either String J
joint parent changed
  | independent parent >= 1 || independent changed >= 1 =
      Left "The singular-value bounds do not establish positive moments."
  | otherwise = Right (O [("linear_denominator", N (denominator slope)),
                          ("linear_numerator", N (numerator slope)), ("method", S method),
                          ("upper_ppm", S (ppm (ceiling (upper * fromInteger ticks))))])
  where
    a = divisor parent
    b = divisor changed
    slope = sum (zipWith (\x y -> abs (a*y - b*x)) (coefficients parent) (coefficients changed)) % (a*b)
    separate = independent parent + independent changed
    (method, value) = case (remainder parent, remainder changed) of
      (Just x, Just y) | slope + x + y < separate -> ("joint", slope + x + y)
      _ -> ("singular", separate)
    upper = value / (1 - independent parent)

-- | Computes or replays verified upper bounds on ordered substituted-to-parent constant ratios for one mass substitution.
certificate :: Input -> Int -> Rational -> Maybe (Rows, Rows) -> Either String J
certificate input atom target directions
  | length points /= length weights || length points < 2 || any ((/= 3) . length) points
    || massDenominator input <= 0 || any (<= 0) weights = Left "Invalid grid or masses."
  | atom < 1 || atom > length weights || target <= 0 =
      Left "Provide a valid one-based atom number and a positive mass."
  | otherwise = do
      (before, after) <- case directions of
        Just pair -> Right pair
        Nothing -> (,) <$> propose weights points <*> propose substituted points
      parent <- linear weights points before
      changed <- linear substituted points after
      axes <- sequence (zipWith joint parent changed)
      pure (O [("atom", N (toInteger atom)), ("axes", O (zip ["A","B","C"] axes)),
               ("directions", A [rowsJSON before, rowsJSON after]), ("input", inputJSON input),
               ("model", S "direct"), ("target", S label), ("version", S version)])
  where
    points = grid input
    weights = mass input
    common = lcm (massDenominator input) (denominator target)
    replace i m
      | i == atom = numerator target * (common `div` denominator target)
      | otherwise = m * (common `div` massDenominator input)
    substituted = zipWith replace [1..] weights
    label = show (numerator target) ++ if denominator target == 1 then "" else '/' : show (denominator target)
