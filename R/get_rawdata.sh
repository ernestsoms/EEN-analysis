#!/bin/bash
# Download the raw data files used by prepare_data.R from the CRAN GitHub
# mirror. Only needed when the packages pcv, ppls, prospectr and fda are not
# installed. Usage: ./get_rawdata.sh [dest_dir]   (default ../rawdata)
set -e
D=${1:-../rawdata}; mkdir -p "$D"
for f in pcv/master/data/corn.RData ppls/master/data/cookie.rda \
         prospectr/master/data/NIRsoil.RData fda/master/data/CanadianWeather.rda; do
  curl -fsSL -o "$D/$(echo $f | tr '/' '_')" "https://raw.githubusercontent.com/cran/$f"
done
ls -l "$D"
