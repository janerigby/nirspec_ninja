#!/bin/tcsh -f
# Download 542 PRISM UNCAL files missing from prism_rawdata.txt.
# Optional first argument: destination directory. Default: ./prism_missing_aws
set download_dir = "prism_missing_aws"
if ( $#argv > 0 ) then
    set download_dir = "$argv[1]"
endif
mkdir -p "$download_dir"
if ( $status != 0 ) exit 1
set failures = 0

echo "[1/542] jw01124004001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124004001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124004001/jw01124004001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124004001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[2/542] jw01124004001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124004001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124004001/jw01124004001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124004001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[3/542] jw01124004001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124004001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124004001/jw01124004001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124004001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[4/542] jw01124004001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124004001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124004001/jw01124004001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124004001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[5/542] jw01124004001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124004001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124004001/jw01124004001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124004001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[6/542] jw01124004001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124004001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124004001/jw01124004001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124004001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[7/542] jw01124005001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[8/542] jw01124005001_04101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_04101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_04101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_04101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[9/542] jw01124005001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[10/542] jw01124005001_08101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_08101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_08101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_08101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[11/542] jw01124005001_10101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_10101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_10101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_10101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[12/542] jw01124005001_12101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_12101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_12101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_12101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[13/542] jw01124005001_14101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_14101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_14101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_14101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[14/542] jw01124005001_16101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_16101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_16101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_16101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[15/542] jw01124005001_18101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_18101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_18101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_18101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[16/542] jw01124005001_20101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_20101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_20101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_20101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[17/542] jw01124005001_22101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_22101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_22101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_22101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[18/542] jw01124005001_24101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_24101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_24101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_24101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[19/542] jw01124005001_26101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_26101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_26101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_26101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[20/542] jw01124005001_28101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_28101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_28101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_28101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[21/542] jw01124005001_30101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_30101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_30101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_30101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[22/542] jw01124005001_32101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01124005001_32101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01124/jw01124005001/jw01124005001_32101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01124005001_32101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[23/542] jw01176311001_03102_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01176311001_03102_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01176/jw01176311001/jw01176311001_03102_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01176311001_03102_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[24/542] jw01176311001_03102_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01176311001_03102_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01176/jw01176311001/jw01176311001_03102_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01176311001_03102_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[25/542] jw01176311001_03102_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01176311001_03102_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01176/jw01176311001/jw01176311001_03102_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01176311001_03102_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[26/542] jw01176311001_03102_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01176311001_03102_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01176/jw01176311001/jw01176311001_03102_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01176311001_03102_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[27/542] jw01180030001_09101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01180030001_09101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01180/jw01180030001/jw01180030001_09101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01180030001_09101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[28/542] jw01180030001_09101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01180030001_09101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01180/jw01180030001/jw01180030001_09101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01180030001_09101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[29/542] jw01180030001_09101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01180030001_09101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01180/jw01180030001/jw01180030001_09101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01180030001_09101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[30/542] jw01208062001_07101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01208062001_07101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01208/jw01208062001/jw01208062001_07101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01208062001_07101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[31/542] jw01211016001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01211016001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01211/jw01211016001/jw01211016001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01211016001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[32/542] jw01211016001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01211016001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01211/jw01211016001/jw01211016001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01211016001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[33/542] jw01211016001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01211016001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01211/jw01211016001/jw01211016001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01211016001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[34/542] jw01215015001_03105_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01215015001_03105_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01215/jw01215015001/jw01215015001_03105_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01215015001_03105_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[35/542] jw01216001001_02105_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216001001_02105_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216001001/jw01216001001_02105_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216001001_02105_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[36/542] jw01216003001_07101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216003001_07101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216003001/jw01216003001_07101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216003001_07101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[37/542] jw01216004001_03105_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216004001_03105_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216004001/jw01216004001_03105_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216004001_03105_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[38/542] jw01216005001_03105_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216005001_03105_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216005001/jw01216005001_03105_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216005001_03105_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[39/542] jw01216008001_08101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216008001_08101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216008001/jw01216008001_08101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216008001_08101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[40/542] jw01216010001_08101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216010001_08101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216010001/jw01216010001_08101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216010001_08101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[41/542] jw01216059001_02105_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216059001_02105_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216059001/jw01216059001_02105_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216059001_02105_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[42/542] jw01216202001_02105_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01216202001_02105_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01216/jw01216202001/jw01216202001_02105_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01216202001_02105_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[43/542] jw01217003001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01217003001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01217/jw01217003001/jw01217003001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01217003001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[44/542] jw01217004001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01217004001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01217/jw01217004001/jw01217004001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01217004001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[45/542] jw01217006001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01217006001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01217/jw01217006001/jw01217006001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01217006001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[46/542] jw01217007001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01217007001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01217/jw01217007001/jw01217007001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01217007001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[47/542] jw01217010001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01217010001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01217/jw01217010001/jw01217010001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01217010001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[48/542] jw01217018001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01217018001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01217/jw01217018001/jw01217018001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01217018001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[49/542] jw01262007001_02105_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01262007001_02105_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01262/jw01262007001/jw01262007001_02105_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01262007001_02105_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[50/542] jw01262008001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01262008001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01262/jw01262008001/jw01262008001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01262008001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[51/542] jw01373020001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01373020001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01373/jw01373020001/jw01373020001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01373020001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[52/542] jw01373020001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01373020001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01373/jw01373020001/jw01373020001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01373020001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[53/542] jw01373020001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01373020001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01373/jw01373020001/jw01373020001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01373020001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[54/542] jw01373020001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01373020001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01373/jw01373020001/jw01373020001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01373020001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[55/542] jw01563001001_04101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[56/542] jw01563001001_04101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[57/542] jw01563001001_04101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[58/542] jw01563001001_04101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[59/542] jw01563001001_04101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[60/542] jw01563001001_04101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[61/542] jw01563001001_04101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[62/542] jw01563001001_04101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[63/542] jw01563001001_04101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_04101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_04101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_04101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[64/542] jw01563001001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[65/542] jw01563001001_06101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[66/542] jw01563001001_06101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[67/542] jw01563001001_06101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[68/542] jw01563001001_06101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[69/542] jw01563001001_06101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[70/542] jw01563001001_06101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[71/542] jw01563001001_06101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[72/542] jw01563001001_06101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_06101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_06101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_06101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[73/542] jw01563001001_08101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[74/542] jw01563001001_08101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[75/542] jw01563001001_08101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[76/542] jw01563001001_08101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[77/542] jw01563001001_08101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[78/542] jw01563001001_08101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[79/542] jw01563001001_08101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[80/542] jw01563001001_08101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[81/542] jw01563001001_08101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_08101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_08101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_08101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[82/542] jw01563001001_10101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[83/542] jw01563001001_10101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[84/542] jw01563001001_10101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[85/542] jw01563001001_10101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[86/542] jw01563001001_10101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[87/542] jw01563001001_10101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[88/542] jw01563001001_10101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[89/542] jw01563001001_10101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[90/542] jw01563001001_10101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563001001_10101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563001001/jw01563001001_10101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563001001_10101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[91/542] jw01563002001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[92/542] jw01563002001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[93/542] jw01563002001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[94/542] jw01563002001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[95/542] jw01563002001_03101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[96/542] jw01563002001_03101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[97/542] jw01563002001_03101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[98/542] jw01563002001_03101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[99/542] jw01563002001_03101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_03101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_03101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_03101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[100/542] jw01563002001_05101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[101/542] jw01563002001_05101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[102/542] jw01563002001_05101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[103/542] jw01563002001_05101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[104/542] jw01563002001_05101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[105/542] jw01563002001_05101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[106/542] jw01563002001_05101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[107/542] jw01563002001_05101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[108/542] jw01563002001_05101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_05101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_05101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_05101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[109/542] jw01563002001_07101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[110/542] jw01563002001_07101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[111/542] jw01563002001_07101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[112/542] jw01563002001_07101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[113/542] jw01563002001_07101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[114/542] jw01563002001_07101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[115/542] jw01563002001_07101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[116/542] jw01563002001_07101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[117/542] jw01563002001_07101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_07101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_07101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_07101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[118/542] jw01563002001_09101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[119/542] jw01563002001_09101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[120/542] jw01563002001_09101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[121/542] jw01563002001_09101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[122/542] jw01563002001_09101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[123/542] jw01563002001_09101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[124/542] jw01563002001_09101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[125/542] jw01563002001_09101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[126/542] jw01563002001_09101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563002001_09101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563002001/jw01563002001_09101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563002001_09101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[127/542] jw01563003001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[128/542] jw01563003001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[129/542] jw01563003001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[130/542] jw01563003001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[131/542] jw01563003001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[132/542] jw01563003001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[133/542] jw01563003001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[134/542] jw01563003001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[135/542] jw01563003001_02101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[136/542] jw01563003001_02103_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[137/542] jw01563003001_02103_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[138/542] jw01563003001_02103_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[139/542] jw01563003001_02103_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[140/542] jw01563003001_02103_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[141/542] jw01563003001_02103_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[142/542] jw01563003001_02103_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[143/542] jw01563003001_02103_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[144/542] jw01563003001_02103_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563003001_02103_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563003001/jw01563003001_02103_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563003001_02103_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[145/542] jw01563004001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[146/542] jw01563004001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[147/542] jw01563004001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[148/542] jw01563004001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[149/542] jw01563004001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[150/542] jw01563004001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[151/542] jw01563004001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[152/542] jw01563004001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[153/542] jw01563004001_02101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[154/542] jw01563004001_02103_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[155/542] jw01563004001_02103_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[156/542] jw01563004001_02103_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[157/542] jw01563004001_02103_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[158/542] jw01563004001_02103_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[159/542] jw01563004001_02103_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[160/542] jw01563004001_02103_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[161/542] jw01563004001_02103_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[162/542] jw01563004001_02103_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563004001_02103_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563004001/jw01563004001_02103_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563004001_02103_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[163/542] jw01563005001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[164/542] jw01563005001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[165/542] jw01563005001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[166/542] jw01563005001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[167/542] jw01563005001_03101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[168/542] jw01563005001_03101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[169/542] jw01563005001_03101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[170/542] jw01563005001_03101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[171/542] jw01563005001_03101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_03101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_03101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_03101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[172/542] jw01563005001_05101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[173/542] jw01563005001_05101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[174/542] jw01563005001_05101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[175/542] jw01563005001_05101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[176/542] jw01563005001_05101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[177/542] jw01563005001_05101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[178/542] jw01563005001_05101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[179/542] jw01563005001_05101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[180/542] jw01563005001_05101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_05101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_05101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_05101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[181/542] jw01563005001_07101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[182/542] jw01563005001_07101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[183/542] jw01563005001_07101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[184/542] jw01563005001_07101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[185/542] jw01563005001_07101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[186/542] jw01563005001_07101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[187/542] jw01563005001_07101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[188/542] jw01563005001_07101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[189/542] jw01563005001_07101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_07101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_07101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_07101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[190/542] jw01563005001_09101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[191/542] jw01563005001_09101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[192/542] jw01563005001_09101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[193/542] jw01563005001_09101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[194/542] jw01563005001_09101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[195/542] jw01563005001_09101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[196/542] jw01563005001_09101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[197/542] jw01563005001_09101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[198/542] jw01563005001_09101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_09101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_09101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_09101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[199/542] jw01563005001_11101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[200/542] jw01563005001_11101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[201/542] jw01563005001_11101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[202/542] jw01563005001_11101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[203/542] jw01563005001_11101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[204/542] jw01563005001_11101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[205/542] jw01563005001_11101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[206/542] jw01563005001_11101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[207/542] jw01563005001_11101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_11101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_11101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_11101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[208/542] jw01563005001_13101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[209/542] jw01563005001_13101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[210/542] jw01563005001_13101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[211/542] jw01563005001_13101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[212/542] jw01563005001_13101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[213/542] jw01563005001_13101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[214/542] jw01563005001_13101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[215/542] jw01563005001_13101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[216/542] jw01563005001_13101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_13101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_13101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_13101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[217/542] jw01563005001_15101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[218/542] jw01563005001_15101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[219/542] jw01563005001_15101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[220/542] jw01563005001_15101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[221/542] jw01563005001_15101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[222/542] jw01563005001_15101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[223/542] jw01563005001_15101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[224/542] jw01563005001_15101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[225/542] jw01563005001_15101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_15101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_15101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_15101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[226/542] jw01563005001_17101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[227/542] jw01563005001_17101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[228/542] jw01563005001_17101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[229/542] jw01563005001_17101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[230/542] jw01563005001_17101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[231/542] jw01563005001_17101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[232/542] jw01563005001_17101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[233/542] jw01563005001_17101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[234/542] jw01563005001_17101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563005001_17101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563005001/jw01563005001_17101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563005001_17101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[235/542] jw01563006001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[236/542] jw01563006001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[237/542] jw01563006001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[238/542] jw01563006001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[239/542] jw01563006001_03101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[240/542] jw01563006001_03101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[241/542] jw01563006001_03101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[242/542] jw01563006001_03101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[243/542] jw01563006001_03101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_03101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_03101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_03101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[244/542] jw01563006001_05101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[245/542] jw01563006001_05101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[246/542] jw01563006001_05101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[247/542] jw01563006001_05101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[248/542] jw01563006001_05101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[249/542] jw01563006001_05101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[250/542] jw01563006001_05101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[251/542] jw01563006001_05101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[252/542] jw01563006001_05101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_05101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_05101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_05101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[253/542] jw01563006001_07101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[254/542] jw01563006001_07101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[255/542] jw01563006001_07101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[256/542] jw01563006001_07101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[257/542] jw01563006001_07101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[258/542] jw01563006001_07101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[259/542] jw01563006001_07101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[260/542] jw01563006001_07101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[261/542] jw01563006001_07101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_07101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_07101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_07101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[262/542] jw01563006001_09101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[263/542] jw01563006001_09101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[264/542] jw01563006001_09101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[265/542] jw01563006001_09101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[266/542] jw01563006001_09101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[267/542] jw01563006001_09101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[268/542] jw01563006001_09101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[269/542] jw01563006001_09101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[270/542] jw01563006001_09101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_09101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_09101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_09101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[271/542] jw01563006001_11101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[272/542] jw01563006001_11101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[273/542] jw01563006001_11101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[274/542] jw01563006001_11101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[275/542] jw01563006001_11101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[276/542] jw01563006001_11101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[277/542] jw01563006001_11101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[278/542] jw01563006001_11101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[279/542] jw01563006001_11101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_11101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_11101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_11101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[280/542] jw01563006001_13101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[281/542] jw01563006001_13101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[282/542] jw01563006001_13101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[283/542] jw01563006001_13101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[284/542] jw01563006001_13101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[285/542] jw01563006001_13101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[286/542] jw01563006001_13101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[287/542] jw01563006001_13101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[288/542] jw01563006001_13101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_13101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_13101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_13101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[289/542] jw01563006001_15101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[290/542] jw01563006001_15101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[291/542] jw01563006001_15101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[292/542] jw01563006001_15101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[293/542] jw01563006001_15101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[294/542] jw01563006001_15101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[295/542] jw01563006001_15101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[296/542] jw01563006001_15101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[297/542] jw01563006001_15101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_15101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_15101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_15101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[298/542] jw01563006001_17101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[299/542] jw01563006001_17101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[300/542] jw01563006001_17101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[301/542] jw01563006001_17101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[302/542] jw01563006001_17101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[303/542] jw01563006001_17101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[304/542] jw01563006001_17101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[305/542] jw01563006001_17101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[306/542] jw01563006001_17101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563006001_17101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563006001/jw01563006001_17101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563006001_17101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[307/542] jw01563007001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[308/542] jw01563007001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[309/542] jw01563007001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[310/542] jw01563007001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[311/542] jw01563007001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[312/542] jw01563007001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[313/542] jw01563007001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[314/542] jw01563007001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[315/542] jw01563007001_02101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[316/542] jw01563007001_02103_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[317/542] jw01563007001_02103_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[318/542] jw01563007001_02103_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[319/542] jw01563007001_02103_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[320/542] jw01563007001_02103_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[321/542] jw01563007001_02103_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[322/542] jw01563007001_02103_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[323/542] jw01563007001_02103_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[324/542] jw01563007001_02103_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563007001_02103_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563007001/jw01563007001_02103_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563007001_02103_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[325/542] jw01563008001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[326/542] jw01563008001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[327/542] jw01563008001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[328/542] jw01563008001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[329/542] jw01563008001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[330/542] jw01563008001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[331/542] jw01563008001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[332/542] jw01563008001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[333/542] jw01563008001_02101_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02101_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02101_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02101_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[334/542] jw01563008001_02103_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[335/542] jw01563008001_02103_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[336/542] jw01563008001_02103_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[337/542] jw01563008001_02103_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[338/542] jw01563008001_02103_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[339/542] jw01563008001_02103_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[340/542] jw01563008001_02103_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[341/542] jw01563008001_02103_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[342/542] jw01563008001_02103_00009_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw01563008001_02103_00009_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw01563/jw01563008001/jw01563008001_02103_00009_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw01563008001_02103_00009_nrs1_uncal.fits"
    @ failures++
endif

echo "[343/542] jw02028003001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02028003001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02028/jw02028003001/jw02028003001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02028003001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[344/542] jw02249001001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02249001001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02249/jw02249001001/jw02249001001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02249001001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[345/542] jw02561002003_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[346/542] jw02561002003_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[347/542] jw02561002003_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[348/542] jw02561002003_03101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_03101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_03101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_03101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[349/542] jw02561002003_03101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_03101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_03101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_03101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[350/542] jw02561002003_03101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_03101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_03101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_03101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[351/542] jw02561002003_05101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_05101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_05101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_05101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[352/542] jw02561002003_05101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_05101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_05101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_05101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[353/542] jw02561002003_05101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_05101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_05101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_05101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[354/542] jw02561002003_05101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_05101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_05101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_05101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[355/542] jw02561002003_05101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_05101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_05101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_05101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[356/542] jw02561002003_05101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_05101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_05101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_05101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[357/542] jw02561002003_07101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_07101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_07101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_07101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[358/542] jw02561002003_07101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_07101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_07101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_07101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[359/542] jw02561002003_07101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_07101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_07101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_07101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[360/542] jw02561002003_07101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_07101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_07101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_07101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[361/542] jw02561002003_07101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02561002003_07101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02561/jw02561002003/jw02561002003_07101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02561002003_07101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[362/542] jw02747001001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747001001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747001001/jw02747001001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747001001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[363/542] jw02747002001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747002001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747002001/jw02747002001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747002001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[364/542] jw02747002001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747002001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747002001/jw02747002001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747002001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[365/542] jw02747002001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747002001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747002001/jw02747002001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747002001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[366/542] jw02747002001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747002001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747002001/jw02747002001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747002001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[367/542] jw02747006001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747006001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747006001/jw02747006001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747006001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[368/542] jw02747006001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747006001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747006001/jw02747006001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747006001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[369/542] jw02747006001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747006001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747006001/jw02747006001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747006001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[370/542] jw02747006001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747006001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747006001/jw02747006001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747006001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[371/542] jw02747007001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747007001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747007001/jw02747007001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747007001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[372/542] jw02747007001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747007001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747007001/jw02747007001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747007001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[373/542] jw02747007001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747007001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747007001/jw02747007001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747007001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[374/542] jw02747007001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw02747007001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw02747/jw02747007001/jw02747007001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw02747007001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[375/542] jw04106007001_05101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04106007001_05101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04106/jw04106007001/jw04106007001_05101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04106007001_05101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[376/542] jw04198001001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198001001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198001001/jw04198001001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198001001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[377/542] jw04198001001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198001001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198001001/jw04198001001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198001001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[378/542] jw04198001001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198001001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198001001/jw04198001001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198001001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[379/542] jw04198001001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198001001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198001001/jw04198001001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198001001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[380/542] jw04198002001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198002001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198002001/jw04198002001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198002001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[381/542] jw04198002001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198002001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198002001/jw04198002001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198002001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[382/542] jw04198002001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198002001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198002001/jw04198002001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198002001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[383/542] jw04198002001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198002001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198002001/jw04198002001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198002001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[384/542] jw04198004001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198004001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198004001/jw04198004001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198004001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[385/542] jw04198004001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198004001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198004001/jw04198004001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198004001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[386/542] jw04198004001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198004001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198004001/jw04198004001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198004001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[387/542] jw04198004001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198004001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198004001/jw04198004001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198004001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[388/542] jw04198005001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198005001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198005001/jw04198005001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198005001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[389/542] jw04198005001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198005001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198005001/jw04198005001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198005001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[390/542] jw04198005001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198005001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198005001/jw04198005001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198005001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[391/542] jw04198005001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04198005001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04198/jw04198005001/jw04198005001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04198005001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[392/542] jw04528013001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04528013001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04528/jw04528013001/jw04528013001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04528013001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[393/542] jw04530003001_04101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04530003001_04101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04530/jw04530003001/jw04530003001_04101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04530003001_04101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[394/542] jw04645001001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645001001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645001001/jw04645001001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645001001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[395/542] jw04645001001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645001001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645001001/jw04645001001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645001001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[396/542] jw04645001001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645001001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645001001/jw04645001001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645001001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[397/542] jw04645001001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645001001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645001001/jw04645001001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645001001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[398/542] jw04645002001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645002001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645002001/jw04645002001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645002001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[399/542] jw04645002001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645002001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645002001/jw04645002001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645002001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[400/542] jw04645002001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645002001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645002001/jw04645002001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645002001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[401/542] jw04645002001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645002001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645002001/jw04645002001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645002001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[402/542] jw04645002001_03101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645002001_03101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645002001/jw04645002001_03101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645002001_03101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[403/542] jw04645002001_03101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645002001_03101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645002001/jw04645002001_03101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645002001_03101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[404/542] jw04645002001_03101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645002001_03101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645002001/jw04645002001_03101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645002001_03101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[405/542] jw04645004001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645004001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645004001/jw04645004001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645004001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[406/542] jw04645005001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[407/542] jw04645005001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[408/542] jw04645005001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[409/542] jw04645005001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[410/542] jw04645005001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[411/542] jw04645005001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[412/542] jw04645005001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[413/542] jw04645005001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645005001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645005001/jw04645005001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645005001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[414/542] jw04645006001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645006001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645006001/jw04645006001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645006001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[415/542] jw04645006001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645006001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645006001/jw04645006001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645006001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[416/542] jw04645006001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645006001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645006001/jw04645006001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645006001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[417/542] jw04645006001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645006001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645006001/jw04645006001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645006001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[418/542] jw04645007001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645007001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645007001/jw04645007001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645007001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[419/542] jw04645007001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645007001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645007001/jw04645007001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645007001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[420/542] jw04645007001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645007001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645007001/jw04645007001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645007001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[421/542] jw04645007001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645007001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645007001/jw04645007001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645007001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[422/542] jw04645008001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645008001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645008001/jw04645008001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645008001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[423/542] jw04645008001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645008001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645008001/jw04645008001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645008001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[424/542] jw04645008001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645008001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645008001/jw04645008001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645008001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[425/542] jw04645009001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645009001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645009001/jw04645009001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645009001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[426/542] jw04645009001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645009001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645009001/jw04645009001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645009001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[427/542] jw04645009001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645009001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645009001/jw04645009001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645009001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[428/542] jw04645010001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645010001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645010001/jw04645010001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645010001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[429/542] jw04645010001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645010001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645010001/jw04645010001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645010001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[430/542] jw04645010001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645010001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645010001/jw04645010001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645010001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[431/542] jw04645010001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645010001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645010001/jw04645010001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645010001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[432/542] jw04645011001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645011001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645011001/jw04645011001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645011001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[433/542] jw04645011001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645011001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645011001/jw04645011001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645011001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[434/542] jw04645011001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645011001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645011001/jw04645011001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645011001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[435/542] jw04645011001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645011001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645011001/jw04645011001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645011001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[436/542] jw04645012001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645012001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645012001/jw04645012001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645012001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[437/542] jw04645012001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645012001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645012001/jw04645012001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645012001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[438/542] jw04645012001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645012001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645012001/jw04645012001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645012001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[439/542] jw04645012001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645012001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645012001/jw04645012001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645012001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[440/542] jw04645013001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645013001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645013001/jw04645013001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645013001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[441/542] jw04645013001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645013001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645013001/jw04645013001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645013001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[442/542] jw04645013001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645013001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645013001/jw04645013001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645013001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[443/542] jw04645013001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw04645013001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw04645/jw04645013001/jw04645013001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw04645013001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[444/542] jw05094013001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094013001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094013001/jw05094013001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094013001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[445/542] jw05094013001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094013001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094013001/jw05094013001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094013001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[446/542] jw05094013001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094013001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094013001/jw05094013001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094013001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[447/542] jw05094013001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094013001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094013001/jw05094013001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094013001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[448/542] jw05094014001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094014001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094014001/jw05094014001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094014001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[449/542] jw05094014001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094014001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094014001/jw05094014001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094014001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[450/542] jw05094014001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094014001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094014001/jw05094014001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094014001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[451/542] jw05094014001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05094014001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05094/jw05094014001/jw05094014001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05094014001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[452/542] jw05324010001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05324010001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05324/jw05324010001/jw05324010001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05324010001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[453/542] jw05324010001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05324010001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05324/jw05324010001/jw05324010001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05324010001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[454/542] jw05324010001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05324010001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05324/jw05324010001/jw05324010001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05324010001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[455/542] jw05324028001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05324028001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05324/jw05324028001/jw05324028001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05324028001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[456/542] jw05324028001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05324028001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05324/jw05324028001/jw05324028001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05324028001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[457/542] jw05324028001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw05324028001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw05324/jw05324028001/jw05324028001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw05324028001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[458/542] jw06368013001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[459/542] jw06368013001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[460/542] jw06368013001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[461/542] jw06368013001_05101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_05101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_05101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_05101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[462/542] jw06368013001_05101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_05101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_05101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_05101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[463/542] jw06368013001_05101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_05101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_05101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_05101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[464/542] jw06368013001_07101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_07101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_07101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_07101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[465/542] jw06368013001_07101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_07101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_07101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_07101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[466/542] jw06368013001_07101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_07101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_07101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_07101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[467/542] jw06368013001_09101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_09101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_09101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_09101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[468/542] jw06368013001_09101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw06368013001_09101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw06368/jw06368013001/jw06368013001_09101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw06368013001_09101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[469/542] jw07076001001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07076001001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07076/jw07076001001/jw07076001001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07076001001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[470/542] jw07076001001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07076001001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07076/jw07076001001/jw07076001001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07076001001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[471/542] jw07076001001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07076001001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07076/jw07076001001/jw07076001001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07076001001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[472/542] jw07076005001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07076005001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07076/jw07076005001/jw07076005001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07076005001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[473/542] jw07076005001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07076005001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07076/jw07076005001/jw07076005001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07076005001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[474/542] jw07076005001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07076005001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07076/jw07076005001/jw07076005001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07076005001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[475/542] jw07335001001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[476/542] jw07335001001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[477/542] jw07335001001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[478/542] jw07335001001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[479/542] jw07335001001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[480/542] jw07335001001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[481/542] jw07335001001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[482/542] jw07335001001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07335001001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07335/jw07335001001/jw07335001001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07335001001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[483/542] jw07677001001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[484/542] jw07677001001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[485/542] jw07677001001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[486/542] jw07677001001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[487/542] jw07677001001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[488/542] jw07677001001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[489/542] jw07677001001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[490/542] jw07677001001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677001001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677001001/jw07677001001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677001001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[491/542] jw07677002001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[492/542] jw07677002001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[493/542] jw07677002001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[494/542] jw07677002001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[495/542] jw07677002001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "[496/542] jw07677002001_02101_00006_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00006_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00006_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00006_nrs1_uncal.fits"
    @ failures++
endif

echo "[497/542] jw07677002001_02101_00007_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00007_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00007_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00007_nrs1_uncal.fits"
    @ failures++
endif

echo "[498/542] jw07677002001_02101_00008_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07677002001_02101_00008_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07677/jw07677002001/jw07677002001_02101_00008_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07677002001_02101_00008_nrs1_uncal.fits"
    @ failures++
endif

echo "[499/542] jw07847001001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847001001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847001001/jw07847001001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847001001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[500/542] jw07847001001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847001001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847001001/jw07847001001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847001001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[501/542] jw07847001001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847001001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847001001/jw07847001001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847001001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[502/542] jw07847001001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847001001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847001001/jw07847001001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847001001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[503/542] jw07847003001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847003001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847003001/jw07847003001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847003001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[504/542] jw07847003001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847003001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847003001/jw07847003001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847003001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[505/542] jw07847003001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847003001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847003001/jw07847003001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847003001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[506/542] jw07847003001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw07847003001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw07847/jw07847003001/jw07847003001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw07847003001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[507/542] jw08204001001_11101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw08204001001_11101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw08204/jw08204001001/jw08204001001_11101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw08204001001_11101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[508/542] jw08204001001_11101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw08204001001_11101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw08204/jw08204001001/jw08204001001_11101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw08204001001_11101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[509/542] jw08204001001_11101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw08204001001_11101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw08204/jw08204001001/jw08204001001_11101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw08204001001_11101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[510/542] jw08976005001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw08976005001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw08976/jw08976005001/jw08976005001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw08976005001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[511/542] jw08976005001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw08976005001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw08976/jw08976005001/jw08976005001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw08976005001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[512/542] jw08976005001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw08976005001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw08976/jw08976005001/jw08976005001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw08976005001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[513/542] jw08976005001_03101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw08976005001_03101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw08976/jw08976005001/jw08976005001_03101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw08976005001_03101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[514/542] jw09263009001_04101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009001_04101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009001/jw09263009001_04101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009001_04101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[515/542] jw09263009001_04101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009001_04101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009001/jw09263009001_04101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009001_04101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[516/542] jw09263009002_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009002_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009002/jw09263009002_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009002_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[517/542] jw09263009002_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009002_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009002/jw09263009002_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009002_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[518/542] jw09263009003_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009003_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009003/jw09263009003_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009003_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[519/542] jw09263009003_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009003_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009003/jw09263009003_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009003_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[520/542] jw09263009004_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009004_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009004/jw09263009004_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009004_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[521/542] jw09263009004_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw09263009004_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw09263/jw09263009004/jw09263009004_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw09263009004_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[522/542] jw10005102001_04101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005102001_04101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005102001/jw10005102001_04101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005102001_04101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[523/542] jw10005102001_04101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005102001_04101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005102001/jw10005102001_04101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005102001_04101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[524/542] jw10005102001_04101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005102001_04101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005102001/jw10005102001_04101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005102001_04101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[525/542] jw10005102001_06101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005102001_06101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005102001/jw10005102001_06101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005102001_06101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[526/542] jw10005102001_06101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005102001_06101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005102001/jw10005102001_06101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005102001_06101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[527/542] jw10005102001_06101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005102001_06101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005102001/jw10005102001_06101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005102001_06101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[528/542] jw10005122001_03101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005122001_03101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005122001/jw10005122001_03101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005122001_03101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[529/542] jw10005122001_03101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005122001_03101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005122001/jw10005122001_03101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005122001_03101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[530/542] jw10005122001_03101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005122001_03101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005122001/jw10005122001_03101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005122001_03101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[531/542] jw10005122001_05101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005122001_05101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005122001/jw10005122001_05101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005122001_05101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[532/542] jw10005122001_05101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005122001_05101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005122001/jw10005122001_05101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005122001_05101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[533/542] jw10005122001_05101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw10005122001_05101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw10005/jw10005122001/jw10005122001_05101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw10005122001_05101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[534/542] jw12488002001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488002001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488002001/jw12488002001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488002001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[535/542] jw12488002001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488002001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488002001/jw12488002001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488002001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[536/542] jw12488101001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488101001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488101001/jw12488101001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488101001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[537/542] jw12488101001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488101001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488101001/jw12488101001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488101001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[538/542] jw12488705001_02101_00001_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488705001_02101_00001_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488705001/jw12488705001_02101_00001_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488705001_02101_00001_nrs1_uncal.fits"
    @ failures++
endif

echo "[539/542] jw12488705001_02101_00002_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488705001_02101_00002_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488705001/jw12488705001_02101_00002_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488705001_02101_00002_nrs1_uncal.fits"
    @ failures++
endif

echo "[540/542] jw12488705001_02101_00003_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488705001_02101_00003_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488705001/jw12488705001_02101_00003_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488705001_02101_00003_nrs1_uncal.fits"
    @ failures++
endif

echo "[541/542] jw12488705001_02101_00004_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488705001_02101_00004_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488705001/jw12488705001_02101_00004_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488705001_02101_00004_nrs1_uncal.fits"
    @ failures++
endif

echo "[542/542] jw12488705001_02101_00005_nrs1_uncal.fits"
curl --fail --location --retry 5 --retry-delay 5 --connect-timeout 30 --continue-at - --output "$download_dir/jw12488705001_02101_00005_nrs1_uncal.fits" "https://stpubdata.s3.amazonaws.com/jwst/public/jw12488/jw12488705001/jw12488705001_02101_00005_nrs1_uncal.fits"
if ( $status != 0 ) then
    echo "FAILED: jw12488705001_02101_00005_nrs1_uncal.fits"
    @ failures++
endif

echo "Finished: $failures failed downloads. Rerun to resume."
if ( $failures > 0 ) exit 1
exit 0
