-- | Storage-model component radii and feasible trial coordinate generators (Section S4).
module Storage (radius, trials, noPreimage) where

import Bounds (Rows, dot)
import Data.List (foldl')
import Data.Ratio ((%), numerator, denominator)

-- | Error message returned when a stored decimal coordinate has no finite binary32 preimage.
noPreimage :: String
noPreimage = "The decimal field has no binary32 preimage."

significands :: Integer
significands = 2 ^ (24 :: Int)

-- | Returns the file-centered component error radius in half-step units for direct, truncate, or binary32 storage (Equation (S12)).
radius :: Rows -> String -> Rational
radius _ "direct" = 1
radius _ "truncate" = 2
radius points "binary32" = (peak + significands + 1) % (significands - 1)
  where peak = maximum (0 : map abs (concat points))
radius _ _ = error "Unknown storage branch."

spacing :: Rational -> Rational
spacing x = 2 ^^ (binade (-126) 128 - 23 :: Int)
  where
    binade lo hi
      | hi - lo == 1 = lo
      | abs x < 2 ^^ mid = binade lo mid
      | otherwise = binade mid hi
      where mid = (lo + hi) `div` 2

binary32 :: Rational -> Rational
binary32 x = signum x * min largest (step * fromInteger (round (abs x / step)))
  where
    step = spacing x
    largest = fromInteger (significands - 1) * 2 ^ (104 :: Int)

options :: String -> Int -> Integer -> Either String [Rational]
options model places component = case model of
  "direct" -> Right [center - offset, center, center + offset]
  "truncate" -> Right [if component > 0 then center else center - 2 * offset,
                       center, if component < 0 then center else center + 2 * offset]
  "binary32"
    | abs (middle - center) > 1 -> Left noPreimage
    | otherwise -> Right [endpoint (-1), middle, endpoint 1]
  _ -> Left "Unknown storage branch."
  where
    center = fromInteger component
    offset = 99999 % 100000
    units = 2 * 10 ^ places
    middle = units * binary32 (center / units)
    endpoint direction
      | abs (units * raw - center) < 1 = units * raw
      | abs (inward - center) < 1 = inward
      | otherwise = middle
      where
        raw = binary32 ((center + direction * offset) / units)
        inward = units * binary32 (raw - direction * spacing raw)

-- | Constructs signed feasible trial geometries along each basis gradient direction for the specified storage model and decimal precision.
trials :: Rows -> Rows -> Rows -> String -> Int -> Either String [(Int, Integer, Rows, Integer)]
trials grid offsets basis model places
  | places < 0 || places > 10 = Left "Invalid decimal precision."
  | length grid /= length offsets || length basis /= 3 ||
    any ((/= 3) . length) (grid ++ offsets ++ basis) = Left "Invalid trial geometry."
  | otherwise = do
      fields <- traverse (traverse (options model places)) grid
      let common = foldl' lcm 1 (map denominator (concat (concat fields)))
          expand q = numerator q * (common `div` denominator q)
          scaled = map (map (map expand)) fields
          point sign = zipWith (zipWith (pick sign)) scaled
          pick sign choices d = choices !! fromInteger (1 + sign * d)
      pure [(axis, sign, point sign directions, common) |
            (axis, u) <- zip [0..] basis, let directions = map (gradient u) offsets, sign <- [1, -1]]
  where
    gradient u row = zipWith (\x y -> signum (x * norm - y * projection)) row u
      where norm = dot u u
            projection = dot u row
