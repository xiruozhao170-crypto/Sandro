"""Download public primary papers and NCEP 850-hPa specific humidity to E:."""
from pathlib import Path
import hashlib
import json
import requests
import xarray as xr

BASE = Path('E:/Sandro Dachuang/pdo_wpsh_mechanism_20261129')
PAPERS = {
    'Newman_2016_PDO_revisited.pdf': 'https://repository.library.noaa.gov/view/noaa/14591/noaa_14591_DS1.pdf',
    'Xie_2016_IPOC_review.pdf': 'https://iprc.soest.hawaii.edu/users/xie/IPOC-2016.pdf',
    'Yang_2022_WPSH.pdf': 'https://hg.iap.ac.cn/ueditor/php/upload/file/20220601/1654044529772698.pdf',
}


def download(url, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        with requests.get(url, stream=True, timeout=(30, 300)) as r:
            r.raise_for_status()
            part = path.with_suffix('.part')
            with part.open('wb') as f:
                for chunk in r.iter_content(1024*1024):
                    f.write(chunk)
            part.replace(path)
    with path.open('rb') as f:
        digest = hashlib.file_digest(f, 'sha256').hexdigest()
    return dict(path=str(path), url=url, bytes=path.stat().st_size, sha256=digest)


if __name__ == '__main__':
    records = []
    for name, url in PAPERS.items():
        try:
            record = download(url, BASE/'papers'/name)
            if (BASE/'papers'/name).read_bytes()[:4] != b'%PDF':
                raise ValueError('Not a PDF')
            records.append(record)
            print('Ready', name, flush=True)
        except Exception as e:
            records.append(dict(url=url, error=str(e)))
            print('Unavailable', name, str(e), flush=True)
    (BASE/'papers/download_manifest.json').write_text(json.dumps(records, indent=2)+'\n')
    url = 'https://psl.noaa.gov/thredds/ncss/grid/Datasets/ncep.reanalysis.derived/pressure/shum.mon.mean.nc'
    params = dict(var='shum', north=50, south=0, west=90, east=160,
                  horizStride=1, vertCoord=850, timeStride=1,
                  time_start='1948-01-01T00:00:00Z', time_end='2014-12-01T00:00:00Z', accept='netcdf4')
    url = requests.Request('GET', url, params=params).prepare().url
    path = BASE/'data/ncep_shum_850_1948_2014.nc'
    record = download(url, path)
    with xr.open_dataset(path) as d:
        assert d.sizes['time'] == 804 and float(d.level.item()) == 850
        record['units'] = d.shum.attrs['units']
    (BASE/'data/humidity_download_manifest.json').write_text(json.dumps(record, indent=2)+'\n')
    print('Ready', path.name, flush=True)
