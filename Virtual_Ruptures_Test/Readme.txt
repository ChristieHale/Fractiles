Source types 9 and 10 (virtual finite ruptures) in one 45.4 fault file: a
gridded source (type 9) and an areal source (type 10), each once with its
strikes and weights listed and once with evenly spaced strikes (negative
number of strikes, no strike or weight lines).

Each source has a single branch and the run has one GMM, so every Monte Carlo
sample is the same curve: every fractile and the mean must equal HAZ's total
hazard (out3). This checks that the fractile program reads past the strike and
edge lines as HAZ does. HAZ alone reads the grid (Hazard/Input/grid.dat).
