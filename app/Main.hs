-- | Command-line entry point for ABCert.
module Main (main) where

import App (run)
import Control.Exception (IOException, catch, displayException)
import System.Environment (getArgs)
import System.Exit (ExitCode(..), exitWith)
import System.IO (hPutStrLn, hSetEncoding, stdout, stderr, utf8)
import Wire (J(..), at, encode, version)

usage :: String
usage = unlines
  [ "ABCert " ++ version ++ " | Rotational constants from stored coordinates"
  , "abcert FILE --digits D --model MODEL [--ppm P | --tolerance T] [OPTIONS]"
  , "abcert ratio FILE --digits D --atom INDEX --mass MASS [OPTIONS]"
  , "abcert --check-math CERT --model MODEL [--ppm P | --tolerance T]"
  , "MODEL   direct | truncate | binary32 | unknown"
  , "OPTIONS --format auto|xyz|v2000|pdb|mmcif|gaussian|orca"
  , "        --orientation input|standard   --masses FILE"
  , "        --out CERT | --verify CERT"
  , "Default tolerance 100 ppm. Atom numbers start at 1."
  ]

-- | Parses CLI flags, invokes App.run, prints JSON output, and maps result status to exit codes 0, 1, 2, or 3.
main :: IO ()
main = do
  mapM_ (`hSetEncoding` utf8) [stdout,stderr]
  args <- getArgs
  case args of
    ["--version"] -> putStrLn ("abcert " ++ version)
    ["--help"] -> putStr usage
    ["ratio","--help"] -> putStr usage
    _ -> execute args `catch` failure
  where
    failure :: IOException -> IO ()
    failure err = do
      hPutStrLn stderr (encode (O [("error",S (displayException err))]))
      exitWith (ExitFailure 2)
    execute args = do
      result <- run args
      putStrLn (encode result)
      case at result "status" of
        S "counterexample" -> exitWith (ExitFailure 1)
        S "undetermined" -> exitWith (ExitFailure 3)
        _ -> pure ()
