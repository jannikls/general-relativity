for d in A B; do (
 cd "$d"
 echo "BEGIN $d"
 mods='Grid Gap Limit Bridge More Moments Spectrum Lift Area Closure Gen'
 if [ "$d" = A ]; then mods="$mods Recouple"; fi
 cd lean
 sha256sum *.lean lean-toolchain check.sh
 for m in $mods Extra; do echo "$m"; bash check.sh -o "$m.olean" "$m.lean"; done
 bash check.sh Audit.lean
 bash check.sh Controls.lean
 if bash check.sh -DmaxErrors=100 Mutants.lean > errors 2>&1; then exit 6; fi
 cat errors
 echo "END $d"
); done
