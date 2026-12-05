#!/bin/bash
# usage: harness/exec.sh <Geant4 11.5.0 install prefix> <command ...>   (run through `pixi run` of a Geant4 env for the datasets)
G=$1; shift
export LD_LIBRARY_PATH=$G/lib:$LD_LIBRARY_PATH
exec "$@"
