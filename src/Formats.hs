-- | Parsers for XYZ, V2000, PDB, mmCIF, Gaussian, and ORCA coordinate files and isotope mass tables.
module Formats (parseInput) where

import Control.Monad (unless, zipWithM)
import Data.Char (isAscii, isDigit, isSpace, toLower)
import Data.List (dropWhileEnd, find, isInfixOf, isPrefixOf, isSuffixOf)
import Data.Maybe (fromMaybe, listToMaybe)
import Data.Ratio (denominator, numerator)
import qualified Data.Set as Set
import System.FilePath (takeExtension)
import Wire (Input(Input), J(..), decimal)

type Result a = Either String a
type Atom = (String, [String])

symbols :: [String]
symbols = words "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn \
                \Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce \
                \Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn \
                \Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"

defaultMasses :: J
defaultMasses = O
    [ ("C", D "12"), ("H", D "1.007825032"), ("O", D "15.99491462"), ("N", D "14.003074")
    , ("F", D "18.99840322"), ("B", D "11.0093054"), ("P", D "30.97376163"), ("S", D "31.972071")
    , ("Cl", D "34.96885268"), ("Br", D "78.9183371"), ("I", D "126.904473"), ("He", D "4.002603254")
    , ("Ne", D "19.99244018"), ("Ar", D "39.96238312"), ("Kr", D "83.911507"), ("Xe", D "131.9041535")
    , ("Se", D "79.9165213"), ("As", D "74.9215965"), ("Si", D "27.97692653")
    ]

masses :: [String] -> J -> Result ([Integer], Integer)
masses labels source = do
    values <- case source of
        A xs | length xs == length labels -> Right xs
        O table -> do
            require (unique (map fst table)) "Repeated element in mass table"
            traverse (\s -> need ("Missing mass for " ++ s) (lookup s table)) labels
        _ -> Left "Use a mass list in atom order or a mapping by element"
    weights <- traverse weight values
    require (all (> 0) weights) "Each isotope mass must be positive"
    let scale = foldr (lcm . denominator) 1 weights
    pure ([numerator w * (scale `div` denominator w) | w <- weights], scale)
  where
    weight (N n) = Right (fromInteger n)
    weight (D s) = decimal s
    weight (S s) = decimal s
    weight _ = Left "Expected a numeric isotope mass"

require :: Bool -> String -> Result ()
require ok message = unless ok (Left message)

need :: String -> Maybe a -> Result a
need message = maybe (Left message) Right

unique :: Ord a => [a] -> Bool
unique xs = Set.size (Set.fromList xs) == length xs

trim, lower :: String -> String
trim = dropWhileEnd isSpace . dropWhile isSpace
lower = map toLower

natural :: String -> Result Int
natural s
    | not (null s) && length s <= 9 && all isDigit s = Right (read s)
    | otherwise = Left "Invalid unsigned integer field"

number :: String -> Result Rational
number s = do
    let (mantissa, suffix) = break (`elem` "Ee") s
        unsigned (c:xs) | c == '+' || c == '-' = xs
        unsigned xs = xs
        power = unsigned (drop 1 suffix)
    require (all (`elem` "0123456789.+-") mantissa &&
             (null suffix || (not (null power) && length power <= 3 && all isDigit power)))
            ("Invalid decimal coordinate " ++ s)
    decimal s

fullOccupancy :: String -> Result ()
fullOccupancy s = number s >>= \x -> require (x == 1) "Full occupancy required"

atom :: String -> Result Atom
atom line = case words line of
    [s,x,y,z] -> Right (s,[x,y,z])
    _ -> Left "Expected an element and three coordinates"

xyz :: [String] -> Result [Atom]
xyz (header:_:rows) = do
    n <- natural (trim header)
    atoms <- traverse atom (filter (not . all isSpace) rows)
    require (length atoms == n) "Expected one XYZ frame with the declared atom count"
    pure atoms
xyz _ = Left "Missing XYZ header"

field :: String -> Int -> Int -> String
field row width start = trim (take width (drop start row))

v2000 :: [String] -> Result [Atom]
v2000 (_:_:_:header:rows) | "V2000" `isSuffixOf` trim header = do
    n <- count header 0
    b <- count header 3
    let (body, rest) = break ((== "M  END") . trim) rows
        (atoms, other) = splitAt n body
        (bonds, props) = splitAt b other
    require (not (null rest) && length body >= n+b && all ((/= "M  END") . trim) (drop 1 rest)
             && all ((/= "$$$$") . trim) (init rows)) "One complete V2000 record required"
    pairs <- traverse (bond n) bonds
    require (unique pairs) "Duplicate V2000 bond"
    mapM_ property props
    traverse site atoms
  where
    count line i = do
        require (length line >= i + 3) "Truncated V2000 field"
        natural (dropWhile (== ' ') (take 3 (drop i line)))
    site line = do
        require (all isAscii line && length line >= 34 && line !! 30 == ' ') "Invalid V2000 atom field"
        require (field line 2 34 `elem` ["","0","00","+0","-0"]) "Use XYZ for isotopes"
        pure (field line 3 31, map (field line 10) [0,10,20])
    bond n line = do
        a <- count line 0
        b <- count line 3
        t <- count line 6
        require (min a b > 0 && a /= b && max a b <= n && t >= 1 && t <= 8) "Invalid V2000 bond"
        pure (min a b, max a b)
    property line = case words line of
        "M":"ISO":_ -> Left "Use XYZ for isotopes"
        (c:_):_ | isDigit c -> Left "Unexpected V2000 atom or bond"
        _ -> Right ()
v2000 _ = Left "V2000 header missing"

pdb :: [String] -> Result [Atom]
pdb = collect False False []
  where
    collect _ _ acc [] = Right (reverse acc)
    collect model ended acc (line:rest) = case field line 6 0 of
        "MODEL" | not model && not ended && null acc -> collect True False acc rest
                | otherwise -> Left "Select one PDB model"
        tag | tag `elem` ["ENDMDL","END"] -> collect model True acc rest
            | tag `elem` ["ATOM","HETATM"] -> do
                require (not ended && all isAscii line && length line >= 78) "Invalid PDB atom row"
                require (line !! 16 == ' ') "Select a single PDB location"
                fullOccupancy (field line 6 54)
                let site = (field line 2 76, map (field line 8) [30,38,46])
                collect model ended (site:acc) rest
            | otherwise -> collect model ended acc rest

orcaHeading :: String
orcaHeading = "CARTESIAN COORDINATES (ANGSTROEM)"

geometry :: String -> Maybe String -> [String] -> Result [Atom]
geometry kind selection rows = do
    heading <- case (kind, selection) of
        ("orca", _) -> Right orcaHeading
        (_, Just "input") -> Right "Input orientation:"
        (_, Just "standard") -> Right "Standard orientation:"
        _ -> Left "Gaussian requires --orientation input or standard"
    let (suffix, before) = break ((== heading) . trim) (reverse rows)
    require (not (null before)) ("Missing " ++ heading)
    case reverse suffix of
        rule:rest | dashed rule && kind == "orca" ->
            traverse atom (takeWhile (\s -> not (all isSpace s || dashed s)) rest)
        rule:h1:h2:bar:rest | dashed rule && dashed bar -> do
            require (any ("Angstroms" `isInfixOf`) [h1,h2]) "Expected coordinates in angstroms"
            let (sites,end) = break dashed rest
            require (not (null end)) "Incomplete Gaussian coordinate table"
            zipWithM gaussian [1..] sites
        _ -> Left "Missing coordinate table header"
  where
    dashed line = let s = trim line in not (null s) && all (== '-') s
    gaussian i line = case words line of
        [idx,num,_,x,y,z] -> do
            j <- natural idx
            n <- natural num
            require (i == j) "Invalid Gaussian atom index"
            require (n >= 1 && n <= length symbols) "Unknown atomic number"
            pure (symbols !! (n-1), [x,y,z])
        _ -> Left "Invalid Gaussian atom row"

cifTokens :: [String] -> Result [String]
cifTokens [] = Right []
cifTokens ((';':first):rows) =
    case break (";" `isPrefixOf`) rows of
        (body,(';':end):rest) | all isSpace end -> ((';' : unlines (first:body)) :) <$> cifTokens rest
        _ -> Left "Invalid mmCIF text field"
cifTokens (line:rows) = scan (dropWhile isSpace line)
  where
    scan [] = cifTokens rows
    scan ('#':_) = cifTokens rows
    scan (q:xs) | q == '"' || q == '\'' = quoted q [] xs
    scan xs = let (s,rest) = break isSpace xs in (s :) <$> scan (dropWhile isSpace rest)
    quoted _ _ [] = Left "Unclosed mmCIF string"
    quoted q acc (c:rest)
        | c == q && maybe True isSpace (listToMaybe rest) = ((q:reverse acc) :) <$> scan (dropWhile isSpace rest)
        | otherwise = quoted q (c:acc) rest

cifSites :: [String] -> [[String]] -> Result [Atom]
cifSites tags rows = do
    let sites = map (zip tags . map value) rows
        column name = lookup ("_atom_site." ++ name)
        model = column "pdbx_pdb_model_num"
        site row = do
            let get name = need ("Missing mmCIF " ++ name) (column name row)
            require (maybe True null (column "label_alt_id" row)) "Unexpected mmCIF alternate location"
            mapM_ fullOccupancy (column "occupancy" row)
            (,) <$> get "type_symbol" <*> traverse get ["cartn_x","cartn_y","cartn_z"]
    require (Set.size (Set.fromList (map model sites)) <= 1) "Select one mmCIF model"
    traverse site sites
  where
    value "." = ""
    value "?" = ""
    value (q:xs) | q `elem` "'\";" = xs
    value s = s

mmcif :: [String] -> Result [Atom]
mmcif rows = do
    items <- cifTokens rows
    case items of
        key:rest | "data_" `isPrefixOf` lower key -> block Set.empty Nothing rest
        _ -> Left "Missing mmCIF data block"
  where
    atomTag = isPrefixOf "_atom_site."
    control s = "_" `isPrefixOf` s || "data_" `isPrefixOf` lower s || lower s `elem` ["loop_","stop_"]
    block _ found [] = need "Missing mmCIF atom_site table" found
    block seen found (key:rest)
        | lower key == "loop_" = do
            let (headers,items) = span ("_" `isPrefixOf`) rest
                tags = map lower headers
                (values,end) = break control items
                next = case end of
                    s:xs | lower s == "stop_" -> xs
                    _ -> end
                n = length tags
                chunks [] = []
                chunks xs = let (row,ys) = splitAt n xs in row : chunks ys
            require (n > 0 && length values `mod` n == 0) "Malformed mmCIF loop"
            require (unique tags && all (`Set.notMember` seen) tags) "Duplicate mmCIF column"
            table <- if any atomTag tags then do
                require (found == Nothing) "Select a single mmCIF atom_site table"
                Just <$> cifSites tags (chunks values)
                else pure found
            block (Set.union seen (Set.fromList tags)) table next
        | "_" `isPrefixOf` key && not (atomTag (lower key)), v:xs <- rest, not (control v) = do
            require (Set.notMember (lower key) seen) "Repeated mmCIF tag"
            block (Set.insert (lower key) seen) found xs
        | otherwise = Left "Expected a single mmCIF block"

-- | Parses a coordinate file, validates decimal grid alignment and element masses, and returns an integer-grid Input.
parseInput :: FilePath -> String -> Int -> String -> Maybe String -> Maybe J -> String -> Result Input
parseInput path raw places requested selection weights digest = do
    require (places >= 0 && places <= 10) "Specify 0 to 10 decimal places"
    require (kind == "gaussian" || selection == Nothing) "--orientation applies only to Gaussian"
    sites <- case kind of
        "xyz" -> xyz rows
        "v2000" -> v2000 rows
        "pdb" -> pdb rows
        "mmcif" -> mmcif rows
        "gaussian" -> geometry kind selection rows
        "orca" -> geometry kind selection rows
        _ -> Left ("Unsupported input format " ++ kind)
    require (length sites >= 2) "At least two atoms required"
    labels <- traverse (element . fst) sites
    coordinates <- traverse (traverse coordinate . snd) sites
    (scaled, divisor) <- masses labels (fromMaybe defaultMasses weights)
    pure (Input digest kind selection places labels coordinates scaled divisor)
  where
    normalize ('\r':'\n':xs) = '\n' : normalize xs
    normalize ('\r':xs) = '\n' : normalize xs
    normalize (x:xs) = x : normalize xs
    normalize [] = []
    rows = dropWhileEnd (all isSpace) (lines (normalize (dropWhile (== '\xfeff') raw)))
    logKind = if any ((== orcaHeading) . trim) rows then "orca" else "gaussian"
    kind = case requested of
        "log" -> logKind
        "auto" -> case lower (takeExtension path) of
            ".xyz" -> "xyz"
            ext | ext `elem` [".sdf",".mol"] -> "v2000"
                | ext `elem` [".pdb",".ent"] -> "pdb"
                | ext `elem` [".cif",".mmcif"] -> "mmcif"
                | ext `elem` [".log",".out"] -> logKind
                | h:_ <- drop 3 rows, "V2000" `isSuffixOf` trim h -> "v2000"
                | otherwise -> "xyz"
        _ -> requested
    element s = need ("Invalid element " ++ s) (find ((== lower s) . lower) symbols)
    coordinate s = do
        x <- number s
        let scaled = x * 10 ^ places
        require (denominator scaled == 1) "Coordinate does not lie on the declared grid"
        pure (2 * numerator scaled)
