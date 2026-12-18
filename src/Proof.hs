-- | Branch-level trial evaluation, certificate assembly, and user-facing JSON reporting.
module Proof (evaluate, report) where

import Bounds
import Control.Monad (unless)
import Data.List (foldl')
import Data.Ratio (numerator, denominator)
import Storage (radius, trials, noPreimage)
import Wire

names, models :: [String]
names = ["A","B","C"]
models = ["direct","truncate","binary32"]

fraction :: Rational -> J
fraction q = A [N (numerator q), N (denominator q)]

data Verdict = Certain | Undetermined | Counterexample deriving (Eq, Ord)

label :: Verdict -> J
label Certain = S "certain"
label Undetermined = S "undetermined"
label Counterexample = S "counterexample"

data Interval = Interval Integer Integer Verdict

interval :: Interval -> [(String,J)]
interval (Interval lo hi v) = [("trial_floor_ticks",N lo), ("upper_ticks",N hi), ("status",label v)]

combine :: Interval -> Interval -> Interval
combine (Interval l u v) (Interval x y w) = Interval (max l x) (max u y) (max v w)

transverseGap :: Bounds -> Rational -> Bool
transverseGap b r = gap > 0 && gap * gap > 16 * sq * first
  where
    first = fromInteger (snd (head (moments b)))
    sq = r * r * fromInteger (3 * total b * total b * scale)
    gap = fromInteger (fst (moments b !! 1)) - first - 4 * sq

branch :: Input -> Rows -> Bounds -> [Int] -> Rational -> String
       -> [(Int,Integer,Rows,Integer)] -> Either String (J,[Interval])
branch input basis bounds axes limit model points = do
  cell <- if model == "truncate" then Just <$> prepare weights coords basis True else pure Nothing
  let candidates = [(brackets (fst (inertia weights p)), d,
                      O [("direction",S (names !! axis)), ("sign",N sign),
                         ("grid_numerator",rowsJSON p), ("grid_denominator",N d)])
                   | (axis,sign,p,d) <- points]
      test j = do
        let improve old (candidate,d,witness)
              | length axes == 3 && not (eligible candidate) = old
              | err > fst old = (err,witness)
              | otherwise = old
              where err = lower (moments bounds !! j) (candidate !! j) d
            (best,w) = foldl' improve (0,Null) candidates
            methods = (bounds,r) : [(c,1) | Just c <- [cell]]
            certain = any (\(b,h) -> proves b j h limit) methods
            verdict | certain = Certain
                    | best > limit = Counterexample
                    | otherwise = Undetermined
            lo = floor (best * fromInteger ticks)
        hi <- minimum <$> traverse (\(b,h) -> ceilingTicks b j h) methods
        unless (lo <= hi && not (certain && best > limit)) (Left "Contradictory bounds")
        let result = Interval lo hi verdict
        pure ((names !! j,O (("witness",w):interval result)),result)
      cells = [("cell",O [("center",transform (\x -> x + signum x)),
                          ("widths",transform (\x -> if x == 0 then 2 else 1)),
                          ("quadratic",N q)]) | Just c <- [cell], Just q <- [cellQuadratic c]]
  (details,results) <- unzip <$> traverse test axes
  pure (O (("radius",fraction r):("axes",O details):cells), results)
  where
    coords = grid input
    weights = mass input
    transform f = rowsJSON (map (map f) coords)
    r = radius coords model

-- | Evaluates one storage model or the three-model union and builds the complete certificate payload.
evaluate :: Input -> Rows -> String -> Rational -> Either String J
evaluate input basis model limit = do
  let coords = grid input
      weights = mass input
      count = length weights
      selected = if model == "unknown" then models else [model]
  unless (count >= 2 && length coords == count && length (elements input) == count
          && all ((==3) . length) coords && all even (concat coords) && all (>0) weights
          && massDenominator input > 0 && digits input >= 0 && digits input <= 10)
    (Left "Invalid grid or masses")
  unless (limit > 0 && limit < 1) (Left "Invalid tolerance")
  unless (all (`elem` models) selected) (Left "Unknown storage model")
  b <- prepare weights coords basis False
  let full = eligible (moments b)
      axes = if full then [0..2] else [1,2]
      base = [("version",S version), ("input",inputJSON input), ("model",S model),
              ("tolerance",fraction limit), ("basis",rowsJSON basis), ("ticks_per_unit",N ticks)]
      empty s = O [("status",S s), ("trial_floor_ticks",Null), ("upper_ticks",Null)]
      -- Only feasible models contribute to the separation radius.
      offsets = snd (inertia weights coords)
      pointsFor m = case trials coords offsets basis m (digits input) of
        Left err | model == "unknown" && m == "binary32" && err == noPreimage -> Right Nothing
        other -> Just <$> other
  choices <- zip selected <$> traverse pointsFor selected
  let feasible = [(m,ps) | (m,Just ps) <- choices]
      rejected = [S m | (m,Nothing) <- choices]
      worst = maximum [radius coords m | (m,_) <- feasible]
  if not full && not (transverseGap b worst)
    then pure (O (base ++ [("reason",S "unproven_transverse_gap"), ("status",label Undetermined),
                           ("branches",O []), ("axes",O [(n,empty "undetermined") | n <- names])]
                       ++ [("infeasible",A rejected) | not (null rejected)]))
    else do
      outcomes <- traverse (uncurry (branch input basis b axes limit)) feasible
      let branches = zip (map fst feasible) (map fst outcomes)
          union = foldl1 (zipWith combine) (map snd outcomes)
          status = maximum [v | Interval _ _ v <- union]
          assessed = [("A",empty "not_applicable") | not full]
                  ++ zip (map (names !!) axes) (map (O . interval) union)
          reason = if full then [] else [("assessed_constants",S "BC"), ("reason",S "transverse_only")]
      pure (O (base ++ reason ++ [("branches",O branches), ("axes",O assessed),
                                  ("status",label status), ("infeasible",A rejected)]))

-- | Formats a certificate payload into the summary JSON report with ppm-formatted bounds and branch verdicts.
report :: J -> Maybe FilePath -> String -> J
report p path scope = O
  [ ("status",get "status"), ("assessed_constants",assessed), ("orientation",input "orientation")
  , ("model",get "model"), ("digits",input "digits"), ("relative_tolerance",get "tolerance")
  , ("scope",S scope), ("reason",get "reason"), ("certificate",maybe Null S path)
  , ("axes",O [(k,summary x) | (k,x) <- fields (get "axes")])
  , ("branches",O [(k,verdict b) | (k,b) <- fields (get "branches")])
  , ("infeasible",if get "infeasible" == Null then A [] else get "infeasible") ]
  where
    get = at p
    input = at (get "input")
    fields (O xs) = xs
    fields _ = []
    display (N n) = S (ppm n)
    display _ = Null
    summary x = O [("status",at x "status"), ("trial_ppm",display (at x "trial_floor_ticks")),
                   ("upper_ppm",display (at x "upper_ticks"))]
    verdict b = label (maximum [classify (at v "status") | (_,v) <- fields (at b "axes")])
    classify (S "certain") = Certain
    classify (S "counterexample") = Counterexample
    classify _ = Undetermined
    assessed = if get "reason" == Null then S "ABC" else get "assessed_constants"
