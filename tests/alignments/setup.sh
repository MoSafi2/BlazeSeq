#!/usr/bin/env bash
# Build the pinned HTSlib and samtools in the ignored work directory.
set -euo pipefail
mkdir -p .pixi/alignment-suite
cd .pixi/alignment-suite
archive=samtools-1.25.tar.bz2
if [[ ! -f $archive ]]; then
    curl -fL --retry 3 "https://github.com/samtools/samtools/releases/download/1.25/$archive" -o "$archive.part"
    mv "$archive.part" "$archive"
fi
echo "8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1  $archive" | sha256sum -c -
tar -xjf "$archive"
cd samtools-1.25
./configure --without-curses --disable-libcurl --disable-s3 --disable-gcs --with-libdeflate
make -j4 samtools
./samtools --version-only
