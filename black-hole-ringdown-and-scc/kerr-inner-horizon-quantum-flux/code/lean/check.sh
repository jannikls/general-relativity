set -eu
mkdir -p .lake/build/lib/lean
lake env lean --version
for m in FluxCore Loss BandData EndpointData Crossings
do
  lake env lean -o ".lake/build/lib/lean/$m.olean" "$m.lean"
  lake env leanchecker -v "$m"
done
lake env lean Check.lean
