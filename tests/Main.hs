module Main where

import App (run)
import Control.Exception (bracket)
import Control.Monad (forM_, unless)
import qualified Data.ByteString.Char8 as Bytes
import Data.Either (isLeft)
import Data.List (isInfixOf, stripPrefix)
import Formats (parseInput)
import SHA256 (digest)
import System.Directory (doesFileExist, getTemporaryDirectory, removeFile)
import System.IO (hClose, openTempFile, readFile')
import System.IO.Error (tryIOError)
import Wire (Input(..), J(..), at, encode, parseJSON)

check :: String -> Bool -> IO ()
check label ok = unless ok (fail label)

reject :: [String] -> IO ()
reject args = tryIOError (run args) >>= check ("Unexpected success: " ++ unwords args) . isLeft

temporary :: String -> (FilePath -> IO a) -> IO a
temporary suffix = bracket acquire cleanup
  where
    acquire = do
      dir <- getTemporaryDirectory
      (path, handle) <- openTempFile dir ("abcert-test." ++ suffix)
      hClose handle
      removeFile path
      pure path
    cleanup path = doesFileExist path >>= \exists -> if exists then removeFile path else pure ()

replace :: String -> String -> String -> String
replace old new text
  | Just rest <- stripPrefix old text = new ++ rest
  | c:cs <- text = c : replace old new cs
  | otherwise = []

xyz, sdf, pdb, cif, orca, gaussian :: String
xyz = "3\nwater\nO 0 0 0\nH 0 0 1\nH 0 1 0\n"
sdf = unlines ["test","model","","  3  2  0     1  0  0  0  0  0999 V2000",
  "    0.0000    0.0000    0.0000 O   0  0","    0.0000    0.0000    1.0000 H   0  0",
  "    0.0000    1.0000    0.0000 H   0  0","  1  2  1  0","  1  3  1  0","M  END","$$$$"]
pdb = unlines ["HETATM    1    O HOH A   1       0.000   0.000   0.000  1.00  0.00           O",
  "HETATM    2    H HOH A   1       0.000   0.000   1.000  1.00  0.00           H",
  "HETATM    3    H HOH A   1       0.000   1.000   0.000  1.00  0.00           H"]
cif = unlines (["data_hoh","_title 'Single molecule'","_notes",";synthetic","text",";","loop_"]
  ++ map ("_atom_site." ++) ["type_symbol","Cartn_x","Cartn_y","Cartn_z","label_alt_id","occupancy","pdbx_PDB_model_num"]
  ++ ["O 0 0 0 . 1 1 # oxygen","'H' 0 0 '1' ? 1.0 1","H 0 1","0 . 1 1"])
orca = "CARTESIAN COORDINATES (ANGSTROEM)\n------\nO 0 0 0\nH 0 0 1\nH 0 1 0\n\n"
gaussian = unlines [" Standard orientation:"," ------"," Center Atomic Atomic Coordinates (Angstroms)",
  " Number Number Type X Y Z"," ------"," 1 8 0 0 0 0"," 2 1 0 0 0 1"," 3 1 0 0 1 0"," ------"]

readers :: IO ()
readers = do
  let standard = Just "standard"
      input = Just "input"
      frame ext text choice = parseInput ("test." ++ ext) text 4 "auto" choice Nothing ""
      table = replace "Standard" "Input" gaussian
      repeated = table ++ gaussian ++ replace "0 0 1\n" "0 0 2\n" table
  forM_ [("XYZ",xyz,"xyz"),("sdf",sdf,"v2000"),("pdb",pdb,"pdb"),("cif",cif,"mmcif"),
         ("log",repeated,"gaussian"),("out",orca ++ orca,"orca")] $ \(ext,text,kind) -> do
    let choice = if kind == "gaussian" then standard else Nothing
    i <- either fail pure (frame ext text choice)
    check ext (format i == kind && orientation i == choice && elements i == ["O","H","H"]
               && grid i == [[0,0,0],[0,0,20000],[0,20000,0]])
  i <- either fail pure (frame "log" repeated input)
  check "Last selected table" (grid i !! 1 == [0,0,40000])
  check "Log selection" (all isLeft [frame "out" orca standard, frame "log" gaussian input,
    frame "log" (unlines (init (lines repeated))) input])
  forM_ [("log",gaussian),("xyz",xyz ++ xyz),("xyz",replace "H " "D " xyz),
         ("sdf",sdf ++ sdf),("mol",replace "M  END" "M  ISO 1 1 18\nM  END" sdf),
         ("mol",replace "  1  3" "  2  1" sdf),("mol",replace "  1  2" "  1  4" sdf),
         ("pdb",replace "1.00 " "0.50 " pdb),("pdb",replace " O HOH" " OAHOH" pdb),
         ("pdb","MODEL 1\n" ++ pdb ++ "ENDMDL\nMODEL 2\n" ++ pdb),("cif",cif ++ cif),
         ("cif",replace "Cartn_x" "fract_x" cif),("cif",replace "Cartn_x" "Cartn_z" cif),
         ("cif",replace "? 1.0" "A 1.0" cif),("cif",replace "? 1.0 1" "? 1.0 2" cif)] $ \(ext,text) ->
    check ("Malformed " ++ ext ++ " " ++ text) (isLeft (frame ext text Nothing))
  forM_ ["1.00001","NaN","1/2","1 2","1e9999"] $ \bad ->
    check bad (isLeft (frame "xyz" (replace "0 1\n" ("0 " ++ bad ++ "\n") xyz) Nothing))

exactInput :: IO ()
exactInput = do
  let raw = "\xfeff\&2\r\ncomment\r\nc .01 -0 1e-4\r\nO 9007199254740993.0001 0 0\r\n"
      parse text = parseJSON text >>= \m -> parseInput "file.xyz" raw 4 "auto" Nothing (Just m) ""
  i <- either fail pure (parse "{\"C\":12,\"O\":\"15.5\"}")
  check "Decimal grid" (grid i == [[200,0,2],[180143985094819860002,0,0]])
  check "Mass scaling" (mass i == [24,31] && massDenominator i == 2)
  j <- either fail pure (parse "[12,15.5000000000000001]")
  check "Exact JSON number" (mass j == [120000000000000000,155000000000000001])
  forM_ ["{\"C\":12,\"C\":13,\"O\":16}","[12]","[0,1]","[16,-1]","[12,true]"] $ \bad ->
    check bad (isLeft (parse bad))
  check "SHA-256" (digest (Bytes.pack "abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")

water :: [String]
water = words "examples/water.xyz --digits 4 --model direct"

roundtrip :: String -> String -> IO ()
roundtrip command expected = temporary "json" $ \path -> do
  let args = words command
      model = last args
  issued <- run (args ++ ["--out",path])
  check command (at issued "status" == S expected && at issued "scope" == S "generation")
  check "Certificate path" (at issued "certificate" == S path)
  saved <- Bytes.readFile path
  reject (args ++ ["--ppm","120","--out",path])
  Bytes.readFile path >>= check "Certificate overwritten" . (== saved)
  replay <- run (args ++ ["--tolerance","0.0001","--verify",path])
  math <- run ["--model",model,"--check-math",path]
  forM_ [(replay,"source_and_mathematics"),(math,"embedded_mathematics_only")] $ \(j,scope) ->
    check scope (at j "scope" == S scope && at j "status" == S expected && at j "axes" == at issued "axes")

assumptions :: IO ()
assumptions = temporary "xyz" $ \source -> temporary "json" $ \proof -> temporary "json" $ \m -> do
  writeFile source xyz
  writeFile m "[16,1,2]"
  let verify opts = reject ([source] ++ opts ++ ["--verify",proof])
      direct = tail water
  _ <- run ([source] ++ direct ++ ["--out",proof])
  mapM_ verify [words "--digits 4 --model truncate",words "--digits 5 --model direct",
                direct ++ ["--ppm","120"],direct ++ ["--masses",m]]
  appendFile source "\n"
  verify direct
  writeFile source "2\nmissing atom\nH 0 0 0\n"
  reject (source:direct)

tampering :: IO ()
tampering = temporary "json" $ \path -> do
  _ <- run (water ++ ["--out",path])
  original <- readFile' path
  doc <- either fail pure (parseJSON original)
  let set [] _ = N 0
      set (key:rest) (O fields) = O [(k, if k == key then set rest v else v) | (k,v) <- fields]
      set _ v = v
      forged = set ["axes","A","upper_ticks"] (at doc "payload")
      envelope hash = encode (O [("payload",forged),("sha256",hash)])
      duplicate = replace "{" "{\"payload\":{}," original
      signed = envelope (S (digest (Bytes.pack (encode forged))))
  check "Test payload changed" (forged /= at doc "payload")
  let attacks = [(duplicate,"Duplicate"), (envelope (at doc "sha256"),"checksum"), (signed,"proof differs")]
  forM_ attacks $ \(record,reason) -> do
    writeFile path record
    result <- tryIOError (run ["--model","direct","--check-math",path])
    check ("Expected rejection for " ++ reason) (either (isInfixOf reason . show) (const False) result)
    reject (water ++ ["--verify",path])

limits :: IO ()
limits = temporary "xyz" $ \path -> do
  let args d m = [path,"--digits",d,"--model",m]
  writeFile path "2\nhydrogen\nH 0 0 0\nH 1 0 0\n"
  linear <- run (args "6" "direct")
  let axis k = at (at (at linear "axes") k) "status"
  check "Linear" (at linear "assessed_constants" == S "BC" && axis "A" == S "not_applicable"
                  && all ((== S "certain") . axis) ["B","C"])
  gap <- run (args "0" "direct")
  check "Transverse gap" (at gap "status" == S "undetermined" && at gap "reason" == S "unproven_transverse_gap")
  writeFile path "3\nSynthetic\nC 1.0000000001 0 0\nC 0 1 0\nC 0 0 1\n"
  reject (args "10" "binary32")
  union <- run (args "10" "unknown")
  check "Empty binary32 preimage" (at union "infeasible" == A [S "binary32"] && at union "status" == S "certain")
  -- A large shift makes the binary32 radius too wide, but neither coordinate has a preimage.
  forM_ [("20000000.75","counterexample"),("20000000.02","undetermined")] $ \(x,expected) -> do
    writeFile path ("2\nSynthetic\nH 20000000.01 0 0\nH " ++ x ++ " 0 0\n")
    refused <- tryIOError (run (args "2" "binary32"))
    check "Preimage before gap" (either (isInfixOf "no binary32 preimage" . show) (const False) refused)
    result <- run (args "2" "unknown")
    check "Feasible models only" (at result "infeasible" == A [S "binary32"] && at result "status" == S expected)
    if expected == "undetermined"
      then check "Unresolved feasible gap" (at result "reason" == S "unproven_transverse_gap")
      else check "Transverse union" (at result "assessed_constants" == S "BC"
                                    && all (\m -> at (at result "branches") m == S expected) ["direct","truncate"])

isotope :: IO ()
isotope = temporary "json" $ \path -> do
  let args m = words "ratio examples/water.xyz --digits 4 --atom 2 --mass" ++ [m]
      d = args "2.014101778"
  issued <- run (d ++ ["--out",path])
  forM_ ["A","B","C"] $ \k -> check ("Ratio " ++ k) (at (at issued k) "upper_ppm" /= Null)
  replay <- run (d ++ ["--verify",path])
  check "Ratio replay" (issued == replay)
  reject (args "2.014101779" ++ ["--verify",path])

main :: IO ()
main = do
  let suite name action = action >> putStrLn ("PASS " ++ name)
  suite "six coordinate formats and malformed input" readers
  suite "exact decimals, isotope masses and SHA-256" exactInput
  suite "four-place water" (roundtrip (unwords water) "counterexample")
  suite "six-place water" (roundtrip "examples/water_6.xyz --digits 6 --model direct" "certain")
  suite "truncation" (roundtrip "examples/water.xyz --digits 4 --model truncate" "counterexample")
  suite "source, precision, tolerance, model and mass binding" assumptions
  suite "duplicate keys and forged proofs with and without a new checksum" tampering
  suite "linear, unresolved gap and empty binary32 preimage" limits
  suite "isotopologue and isotope mismatch" isotope
  local <- doesFileExist "local-inputs/14208.sdf"
  if local then do
    suite "QM9 14208 binary32" (roundtrip "local-inputs/14208.sdf --digits 4 --model binary32" "certain")
    suite "QM9 42139 direct" (roundtrip "local-inputs/42139.xyz --digits 4 --model direct" "undetermined")
    suite "QM9 17954 union" (roundtrip "local-inputs/17954.xyz --digits 4 --model unknown" "counterexample")
  else putStrLn "SKIP three local QM9 checks (local-inputs not included)"
