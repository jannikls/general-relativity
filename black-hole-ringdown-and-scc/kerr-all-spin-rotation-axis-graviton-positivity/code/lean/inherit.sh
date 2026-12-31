#!/bin/bash
source config.sh
for m in Cover Numbers Merger Half Endpoint Finite Joined LocalBounds OuterCover Frequency PanelCover Barrier Comparison BarrierCover Adaptive AdaptiveCover Window LatitudeCover; do
 echo "checking $m"
 lean -j4 -o "$m.olean" "$m.lean"
done
echo PASS
