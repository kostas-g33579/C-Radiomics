#!/usr/bin/env bash
# Makes the release archive from a built tree.
#
# usage: package.sh <build folder> <output folder>
#
# The radc program is linked again, statically, and replaces <build folder>/radc, so
# that ctest run afterwards tests the program that ships.
set -euo pipefail

build=$1
out=$2
root=$(cd "$(dirname "$0")/.." && pwd)
version=$(sed -n 's/^project(C_Radiomics VERSION \([0-9.]*\) .*/\1/p' "$root/CMakeLists.txt")
name=c-radiomics-$version-linux-x86_64
folder=$out/$name

object=$(find "$build/CMakeFiles/radc_cli.dir" -name 'radc.c.o')
"${CC:-gcc}" -static "$object" "$build/libradc.a" -lz -lm -o "$build/radc"
strip "$build/radc"

rm -rf "$folder"
mkdir -p "$folder/bin" "$folder/lib" "$folder/include/radc" "$folder/python" "$folder/docs"
cp "$build/radc" "$folder/bin/"
cp "$build/libradc.so" "$build/libradc.a" "$folder/lib/"
cp "$root"/include/radc/*.h "$folder/include/radc/"
cp "$root/python/radc.py" "$folder/python/"
cp "$root/docs/cli.md" "$root/docs/features.md" "$root/docs/python.md" "$folder/docs/"
cp "$root/LICENSE" "$root/THIRD_PARTY_NOTICES.md" "$root/README.md" "$root/CITATION.cff" "$folder/"
commit=$(git -C "$root" rev-parse HEAD 2>/dev/null || echo unknown)
cat > "$folder/SOURCE.txt" <<EOF
C_Radiomics $version, commit $commit.
Source code (AGPL-3.0-or-later): https://github.com/kostas-g33579/C-Radiomics
EOF

tar -C "$out" --owner=0 --group=0 -czf "$out/$name.tar.gz" "$name"
(cd "$out" && sha256sum "$name.tar.gz" > "$name.tar.gz.sha256")
rm -rf "$folder"
echo "$out/$name.tar.gz"
