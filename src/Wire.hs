-- | Exact rational parsing, canonical JSON serialization, and certificate wire-format codecs.
module Wire (J(..), Input(..), version, decimal, ppm, at, parseJSON, encode,
             rowsJSON, inputJSON, rows, embedded) where

import Control.Monad (unless)
import Data.Char (chr, isDigit, ord)
import Data.List (intercalate, sortOn)
import Data.Maybe (fromMaybe)
import Data.Ratio ((%))
import qualified Data.Set as Set
import Numeric (readHex, showHex)
import Text.Parsec hiding (lower, upper)
import Text.Parsec.String (Parser)

-- | Current ABCert certificate and executable version string.
version :: String
version = "0.1.0rc1"

data Input = Input
  { sha256 :: String, format :: String, orientation :: Maybe String, digits :: Int
  , elements :: [String], grid :: [[Integer]], mass :: [Integer], massDenominator :: Integer
  } deriving (Eq, Show)

data J = N Integer | S String | A [J] | O [(String, J)] | Null | D String | B Bool
  deriving (Eq, Show)

-- | Parses a decimal, scientific-notation, or integer-fraction string into an exact Rational.
decimal :: String -> Either String Rational
decimal raw = case words raw of
  [s] | length s <= 4096 -> case break (== '/') s of
    (a, '/':b) -> do
      p <- integer a
      q <- integer b
      if q == 0 then Left "Zero denominator" else Right (p % q)
    _ -> do
      let (base, suffix) = break (`elem` "eE") s
          (whole, part) = break (== '.') base
          frac = drop 1 part
      power <- if null suffix then Right 0 else integer (drop 1 suffix)
      unless (abs power <= 4096 && all isDigit frac) invalid
      units <- integer (whole ++ frac)
      pure (fromInteger units * 10 ^^ (power - toInteger (length frac)))
  _ -> invalid
  where
    invalid = Left "Invalid numeric field"
    integer ('-':s) = negate <$> natural s
    integer ('+':s) = natural s
    integer s = natural s
    natural s | not (null s) && all isDigit s = Right (read s :: Integer)
              | otherwise = invalid

-- | Formats an integer count of 10^-12 relative-error ticks as a parts-per-million string with six decimal places.
ppm :: Integer -> String
ppm n = show whole ++ "." ++ tail (show (1000000 + fraction))
  where (whole, fraction) = n `divMod` 1000000

-- | Looks up a key in a JSON object value, returning Null when absent or not an object.
at :: J -> String -> J
at (O fields) key = fromMaybe Null (lookup key fields)
at _ _ = Null

-- | Serializes a J value into deterministic minified JSON with object keys sorted lexicographically.
encode :: J -> String
encode (N n) = show n
encode (D s) = s
encode (S s) = "\"" ++ concatMap escape s ++ "\""
  where
    escape '"' = "\\\""
    escape '\\' = "\\\\"
    escape c | ord c < 32 = "\\u" ++ tail (showHex (65536 + ord c) "")
             | otherwise = [c]
encode (A xs) = "[" ++ intercalate "," (map encode xs) ++ "]"
encode (O xs) = "{" ++ intercalate "," [encode (S k) ++ ":" ++ encode v | (k,v) <- sortOn fst xs] ++ "}"
encode (B b) = if b then "true" else "false"
encode Null = "null"

-- | Parses a JSON string into J, rejecting duplicate object keys and nesting deeper than 64 levels.
parseJSON :: String -> Either String J
parseJSON = either (Left . show) Right . parse (ws *> value 0 <* eof) "JSON"
  where
    ws = skipMany (oneOf " \t\r\n")
    symbol c = char c <* ws
    quoted = between (char '"') (char '"') (many character)
    character = satisfy (\c -> c >= ' ' && c /= '"' && c /= '\\') <|> (char '\\' *> escaped)
    escaped = choice [v <$ char k | (k,v) <- zip "\"\\/bfnrt" "\"\\/\b\f\n\r\t"] <|> do
      h <- char 'u' *> count 4 hexDigit
      let code = fst (head (readHex h))
      unless (code < 0xd800 || code > 0xdfff) (fail "Invalid scalar")
      pure (chr code)
    value :: Int -> Parser J
    value depth
      | depth > 64 = fail "Excessive nesting"
      | otherwise = choice
          [ between (symbol '{') (symbol '}') object
          , A <$> between (symbol '[') (symbol ']') (next `sepBy` symbol ',')
          , S <$> quoted, Null <$ string "null", B True <$ string "true"
          , B False <$ string "false", number ] <* ws
      where
        next = value (depth+1)
        field = (,) <$> (quoted <* ws <* symbol ':') <*> next
        object = do
          fields <- field `sepBy` symbol ','
          unless (Set.size (Set.fromList (map fst fields)) == length fields) (fail "Duplicate key")
          pure (O fields)
    number = do
      sign <- option "" (string "-")
      whole <- string "0" <|> many1 digit
      frac <- option "" ((:) <$> char '.' <*> many1 digit)
      power <- option "" ((:) <$> oneOf "eE" <*> ((++) <$> option "" exponentSign <*> many1 digit))
      let s = sign ++ whole ++ frac ++ power
      unless (length s <= 4096) (fail "Numeric field too long")
      pure (if null frac && null power then N (read s) else D s)
    exponentSign = (:[]) <$> oneOf "+-"

-- | Encodes a matrix of integers as a nested JSON array.
rowsJSON :: [[Integer]] -> J
rowsJSON = A . map (A . map N)

-- | Serializes an Input record into its certificate JSON object representation.
inputJSON :: Input -> J
inputJSON i = O $
  [ ("sha256", S (sha256 i)), ("format", S (format i)), ("digits", N (toInteger (digits i)))
  , ("elements", A (map S (elements i))), ("grid", rowsJSON (grid i))
  , ("mass", A (map N (mass i))), ("mass_denominator", N (massDenominator i)) ]
  ++ maybe [] (\x -> [("orientation", S x)]) (orientation i)

integerField :: J -> Either String Integer
integerField (N n) = Right n
integerField _ = Left "Expected an integer"

-- | Decodes a JSON array of 3-element integer arrays into a list of coordinate or basis rows.
rows :: J -> Either String [[Integer]]
rows (A rs) = traverse row rs
  where
    row (A xs) | length xs == 3 = traverse integerField xs
    row _ = Left "Expected three coordinates"
rows _ = Left "Expected a matrix"

-- | Reconstructs and validates an Input record from the embedded JSON payload of a certificate.
embedded :: J -> Either String Input
embedded j = do
  let get = at j
      str (S s) = Right s
      str _ = Left "Expected a string"
      list f (A xs) = traverse f xs
      list _ _ = Left "Expected an array"
  d <- integerField (get "digits")
  unless (d >= 0 && d <= 10) (Left "Invalid precision")
  let frame = get "orientation"
  Input <$> str (get "sha256") <*> str (get "format")
        <*> (if frame == Null then Right Nothing else Just <$> str frame)
        <*> pure (fromInteger d) <*> list str (get "elements") <*> rows (get "grid")
        <*> list integerField (get "mass") <*> integerField (get "mass_denominator")
