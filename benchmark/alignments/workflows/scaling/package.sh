#!/usr/bin/env bash
# Build the Broadwell driver. Write a tar archive without BAM data to stdout.
set -euo pipefail
w=benchmark/alignments/workflows
s=$w/scaling
r=.pixi/workflows/rolling
h=${HTSLIB_PREFIX:?Set HTSLIB_PREFIX to the stock HTSlib prefix}
stage=$(mktemp -d)
trap 'rm -rf -- "$stage"' EXIT
mkdir "$stage/lib"
pixi run mojo build --Werror -O3 -g2 --target-cpu broadwell \
    --target-features=-gfni,-vaes,-vpclmulqdq,-avxvnni,-sha,-avx512f \
    -I . "$w/blaze.mojo" -o "$stage/blaze" >&2
cp -L "$r"/{hts,noodles,measure,*.ref} "$s"/{sweep,residency,topology}.py "$w/fetch.sh" "$stage/"
cp -L .pixi/envs/default/lib/{libAsyncRTRuntimeGlobals.so,libKGENCompilerRTShared.so,libLLVMSupport.so,libMSupportGlobals.so,libgcc_s.so.1,libstdc++.so.6} "$stage/lib/"
cp -L "$h"/lib/{libbz2.so.1.0,libdeflate.so.0,libhts.so.3,liblzma.so.5,libz.so.1} "$stage/lib/"
ln -s libdeflate.so.0 "$stage/lib/libdeflate.so"
(cd "$stage" && sha256sum blaze hts measure noodles lib/* *.ref *.py fetch.sh > hashes)
(cd "$r" && sha256sum atac.bam rna.bam ont.bam) >> "$stage/hashes"
tar -C "$stage" -cf - .
