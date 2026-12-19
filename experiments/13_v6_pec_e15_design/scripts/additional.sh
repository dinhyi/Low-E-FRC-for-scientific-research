set -eu
cd source/warpx-26.11/Source
sed -n '902,916p' Initialization/WarpXInitData.cpp
grep -nE 'isPeriodic|ready.txt|112|160|abort|Abort|if .*return' $(find . -name LowEFRC.H)
find . \( -name WarpXPushFieldsEM.cpp -o -name WarpXFieldBoundaries.cpp -o -name EvolveB.cpp -o -name WarpXInitEB.cpp -o -name WarpXInitExternalFields.cpp -o -name WarpXInit.cpp -o -name '*EB*.cpp' \) -print0 | xargs -0 sha256sum
grep -rinE 'hybrid.*(embedded boundary| EB |embedded boundaries)|embedded boundar.*hybrid|EB .*Hybrid' --include='*.cpp' . | head -18
date -Is; df -PB1 "$HOME"
