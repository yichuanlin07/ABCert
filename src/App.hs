{-# LANGUAGE CPP #-}
-- | Command-line option parsing, file I/O, and certificate workflow orchestration.
module App (run) where

import Bounds (propose)
import Control.Exception (bracket)
import Control.Monad (unless, when)
import Data.List (isPrefixOf)
import Data.Maybe (fromMaybe, isJust)
import qualified Data.ByteString as BS
import qualified Data.Text as T
import Data.Text.Encoding (decodeUtf8', encodeUtf8)
import Formats (parseInput)
import Proof (evaluate, report)
import qualified Ratio
import SHA256 (digest)
import Text.Read (readMaybe)
import Wire
#ifdef mingw32_HOST_OS
import qualified System.Win32.File as W
#else
import System.IO (hClose)
import System.Posix.IO (OpenMode(WriteOnly), defaultFileFlags, exclusive, creat, openFd, fdToHandle)
#endif

writeNew :: FilePath -> BS.ByteString -> IO ()
#ifdef mingw32_HOST_OS
writeNew path bytes = BS.useAsCStringLen bytes $ \(buffer,size) -> do
  let create = W.createFile path W.gENERIC_WRITE 0 Nothing W.cREATE_NEW W.fILE_ATTRIBUTE_NORMAL Nothing
  bracket create W.closeHandle $ \handle -> do
    n <- W.win32_WriteFile handle buffer (fromIntegral size) Nothing
    unless (fromIntegral n == size) (fail "Incomplete certificate")
#else
writeNew path bytes = bracket create hClose (`BS.hPut` bytes)
  where
    create = openFd path WriteOnly defaultFileFlags {exclusive=True, creat=Just 0o600} >>= fdToHandle
#endif

checked :: Either String a -> IO a
checked = either fail pure

utf8 :: BS.ByteString -> IO String
utf8 = either (fail . show) (pure . T.unpack) . decodeUtf8'

readJSON :: FilePath -> IO J
readJSON path = BS.readFile path >>= utf8 >>= checked . parseJSON . dropWhile (== '\xfeff')

serialize :: J -> BS.ByteString
serialize = encodeUtf8 . T.pack . encode

envelope :: J -> J
envelope payload = O [("payload",payload), ("sha256",S (digest (serialize payload)))]

openCertificate :: FilePath -> IO J
openCertificate path = do
  record <- readJSON path
  let payload = at record "payload"
  unless (payload /= Null && encode record == encode (envelope payload)) (fail "Certificate checksum mismatch")
  pure payload

type Options = [(String,String)]

options :: [String] -> [String] -> Either String Options
options allowed = go []
  where
    go opts [] = Right opts
    go opts (arg:rest)
      | any ((== key) . fst) opts = Left ("Repeated argument " ++ key)
      | key == "file" = go ((key,arg):opts) rest
      | key `notElem` allowed = Left ("Unknown option " ++ arg)
      | val:xs <- rest, not ("--" `isPrefixOf` val) = go ((key,val):opts) xs
      | otherwise = Left ("Missing value for " ++ arg)
      where key = if "--" `isPrefixOf` arg then arg else "file"

required :: Options -> String -> IO String
required opts k = maybe (fail ("Specify " ++ k)) pure (lookup k opts)

index :: Options -> String -> IO Int
index opts k = do
  value <- required opts k
  case readMaybe value :: Maybe Integer of
    Just n | n >= 0 && n <= toInteger (maxBound :: Int) -> pure (fromInteger n)
    _ -> fail ("Expected a nonnegative integer for " ++ k)

source :: Options -> IO Input
source opts = do
  path <- required opts "file"
  places <- index opts "--digits"
  bytes <- BS.readFile path
  text <- utf8 bytes
  weights <- traverse readJSON (lookup "--masses" opts)
  let kind = fromMaybe "auto" (lookup "--format" opts)
  unless (kind `elem` words "auto xyz v2000 pdb mmcif gaussian orca") (fail "Invalid format")
  checked (parseInput path text places kind (lookup "--orientation" opts) weights (digest bytes))

-- | Dispatches rotational-constant or isotope-ratio certificate generation and verification from CLI arguments.
run :: [String] -> IO J
run args = do
  let (ratio,rest) = case args of
        "ratio":xs -> (True,xs)
        _ -> (False,args)
      common = words "--digits --format --orientation --masses --verify --out"
      modes = if ratio then words "--atom --mass" else words "--model --ppm --tolerance --check-math"
  opts <- checked (options (common ++ modes) rest)
  let opt k = lookup k opts
      has = isJust . opt
      math = has "--check-math"
      path = opt (if math then "--check-math" else "--verify")
      scope | math = "embedded_mathematics_only"
            | has "--verify" = "source_and_mathematics"
            | otherwise = "generation"
  when (math && any has ("file":common)) (fail "Math-only checks cannot take source or output options")
  when (has "--out" && has "--verify") (fail "Choose either --out or --verify")
  when (has "--ppm" && has "--tolerance") (fail "Choose one tolerance")
  old <- traverse openCertificate path
  input <- case old of
    Just p | math -> checked (embedded (at p "input"))
    _ -> source opts
  result <- if ratio then do
      atom <- index opts "--atom"
      target <- required opts "--mass" >>= checked . decimal
      let directions p = case at p "directions" of
            A [a,b] -> (,) <$> rows a <*> rows b
            _ -> Left "Invalid isotope directions"
      checked (traverse directions old >>= Ratio.certificate input atom target)
    else do
      model <- required opts "--model"
      limit <- checked $ case opt "--tolerance" of
        Just s -> decimal s
        Nothing -> (/1000000) <$> decimal (fromMaybe "100" (opt "--ppm"))
      basis <- checked $ case old of
        Just p -> rows (at p "basis")
        Nothing -> propose (mass input) (grid input)
      checked (evaluate input basis model limit)
  case old of
    Just p -> unless (encode result == encode p) (fail "Source, model, isotope, tolerance or proof differs")
    Nothing -> mapM_ (\f -> writeNew f (serialize (envelope result))) (opt "--out")
  let destination = if isJust path then path else opt "--out"
  pure (if ratio then at result "axes" else report result destination scope)
