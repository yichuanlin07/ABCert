module Main where

import App (run)
import Control.Exception (evaluate)
import Control.Monad (forM_, unless, when)
import Data.List (intercalate)
import GHC.Clock (getMonotonicTimeNSec)
import System.IO (IOMode(..), hFileSize, hPutStrLn, withFile, withBinaryFile)
import Wire (J(..), at, encode)

timed :: [String] -> IO (J, Double)
timed args = do
  start <- getMonotonicTimeNSec
  report <- run args
  evaluate (foldr seq () (encode report))
  end <- getMonotonicTimeNSec
  pure (report, fromIntegral (end - start) / 1e6)

main :: IO ()
main = withFile "performance.csv" WriteMode $ \logFile -> do
  hPutStrLn logFile "atoms,model,repeat,generation_ms,verification_ms,bytes"
  forM_ ["3","6","10","20","50","100","200"] $ \n ->
    forM_ ["direct","truncate","binary32","unknown"] $ \model ->
      forM_ [-1..11 :: Int] $ \i -> do
        let path = intercalate "-" [n,model,show i] ++ ".json"
            command action = [n ++ ".xyz","--digits","4","--model",model,action,path]
        (generated, generation) <- timed (command "--out")
        (verified, verification) <- timed (command "--verify")
        let agrees key = at generated key /= Null && at generated key == at verified key
        unless (at generated "scope" == S "generation" && at verified "scope" == S "source_and_mathematics"
                && all agrees ["status","axes","branches"]) (fail "Replay mismatch")
        when (i > 0) $ do
          size <- withBinaryFile path ReadMode hFileSize
          hPutStrLn logFile (intercalate "," [n,model,show i,show generation,show verification,show size])
  putStrLn "Verified 364 generation and replay pairs including 56 warmups."
