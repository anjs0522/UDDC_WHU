import csv
import gzip
import itertools
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tarfile
import tempfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PROJECT = Path.home() / 'project'
DATA = PROJECT / 'RT-ionophere' / 'Data'
GAMP = PROJECT / 'gamp'
SCRATCH = Path.home() / 'scratch'
ORIGINAL = SCRATCH / 'ppp_df_diagnosis_20261211.PfHati' / 'corrected_gim'
ION_RUN = SCRATCH / 'ionc_0005_2020_2024_275_305'
OSB_ROOT = SCRATCH / 'DCBOSB_evalute'
PRODUCTS = {2020: ('WRTG', 'USRG'), 2024: ('WRTG', 'USRG', 'CRTG', 'IRTG')}
SNX = {2020: 'igs20P2127.snx', 2024: 'IGS0OPSSNX_20242870000_07D_07D_SOL.snx'}
FIELDS = ('year', 'doy', 'site', 'mode', 'product', 'start_hour',
          'status', 'valid_epochs', 'convergence_min', 'common_post_epochs',
          'post_3d_rmse_m')
DAYS = [(year, day) for year in PRODUCTS for day in range(275, 306)]

def ion_path(product, year, day):
    if product == 'WRTG':
        return ION_RUN / f'{year}/{day:03d}/Data/products/realtime_iono/{year}_0.0005/wrtg{day:03d}0.{year%100:02}i'
    if product == 'CRTG':
        return GAMP / f'ion/CRTG/{year}/CAS1OPSRTS_{year}{day:03d}0000_01D_05M_GIM.INX'
    return GAMP / f'ion/{product}/{year}/{product.lower()}{day:03d}0.{year%100:02}i'

def prepare_osb(year, day, target):
    if year == 2024:
        src = OSB_ROOT / f'downloaded/OSB/WHU/2024/WUM0MGXFIN_2024{day:03d}0000_01D_01D_OSB.BIA.gz'
        if not src.is_file():
            raise FileNotFoundError(src)
        with gzip.open(src, 'rb') as inp, target.open('wb') as out:
            shutil.copyfileobj(inp, out)
    else:
        src = OSB_ROOT / f'OSB/OSB/WHU/2020/WHU0MGXRAP_2020{day:03d}0000_01D_01D_OSB.BIA'
        if not src.is_file():
            raise FileNotFoundError(src)
        shutil.copyfile(src, target)

def calendar(parts):
    y, mo, d, h, mi = map(int, parts[:5])
    return datetime(y, mo, d, h, mi) + timedelta(seconds=float(parts[5]))

def map_range(path, date):
    first = last = None
    in_tec = False
    with path.open('rb') as stream:
        for row in stream:
            label = row[60:].strip()
            if label == b'START OF TEC MAP':
                in_tec = True
            elif label == b'END OF TEC MAP':
                in_tec = False
            elif in_tec and label == b'EPOCH OF CURRENT MAP':
                tick = (calendar(row[:60].split()) - date).total_seconds() / 30
                first = tick if first is None else min(first, tick)
                last = tick if last is None else max(last, tick)
    if first is None or first == last:
        raise ValueError(f'Invalid TEC time coverage: {path}')
    return math.ceil(first), math.floor(last - 1)

def prepare_nav(source, target):
    raw = source.read_text().splitlines()
    version = int(float(raw[0][:9]))
    if version == 3:
        shutil.copyfile(source, target)
        return
    if version != 2:
        raise ValueError(f'Unsupported broadcast RINEX: {source}')
    end = next(i for i, line in enumerate(raw) if 'END OF HEADER' in line)
    output = ['     3.03           N: GNSS NAV DATA    G: GPS              RINEX VERSION / TYPE']
    output += [line for line in raw[1:end+1] if 'LEAP SECONDS' in line or 'END OF HEADER' in line]
    data = [line for line in raw[end+1:] if line.strip()]
    if len(data) % 8:
        raise ValueError(f'Incomplete GPS navigation records: {source}')
    for i in range(0, len(data), 8):
        header = data[i]
        prn, year, mo, day, hh, mi, sec = header[:22].split()
        if not float(sec).is_integer():
            raise ValueError(f'Fractional RINEX 2 ephemeris epoch: {header}')
        output.append(f'G{int(prn):02} {2000+int(year):04} {int(mo):02} {int(day):02} '
                      f'{int(hh):02} {int(mi):02} {int(float(sec)):02}' + header[22:])
        output.extend(' ' + line for line in data[i+1:i+8])
    target.write_text('\n'.join(output) + '\n', encoding='ascii')

def read_rinex_header(stream):
    header = []
    antenna = b''
    for row in stream:
        header.append(row)
        if row[60:].strip() == b'ANT # / TYPE':
            fields = row[20:40].split()
            antenna = fields[0].upper() if fields else b''
        if row[60:].strip() == b'END OF HEADER':
            return header, antenna
    raise ValueError('RINEX observation header incomplete')

def split_obs(source, stage, date, first, last, hours):
    with source.open('rb') as inp:
        header, _ = read_rinex_header(inp)
        if int(float(header[0][:9])) != 3:
            raise ValueError(f'Observation RINEX 3 required: {source}')
        paths = {hour: stage / f'{source.stem}_{hour:02d}.obs' for hour in (-1, *hours)}
        files = {hour: path.open('wb') for hour, path in paths.items()}
        try:
            for stream in files.values():
                stream.writelines(header)
            selected = ()
            seen = set()
            for row in inp:
                if row.startswith(b'>'):
                    vals = row[1:].split()
                    exact = (calendar(vals) - date).total_seconds()
                    tick = round(exact / 30)
                    hour = tick // 720 * 6
                    selected = ()
                    if abs(exact - tick * 30) <= 1.1 and first <= tick <= last:
                        if int(vals[6]) not in (0, 1) or tick not in seen:
                            selected = (-1, hour) if hour in hours else (-1,)
                            if int(vals[6]) in (0, 1):
                                seen.add(tick)
                for hour in selected:
                    files[hour].write(row)
        finally:
            for stream in files.values():
                stream.close()
    return paths

def prepare_antex(models, target):
    source = GAMP / 'atx/igs20.atx'
    with source.open('rb') as inp, target.open('wb') as out:
        current = []
        keep = False
        in_header = True
        for row in inp:
            label = row[60:].strip()
            if in_header:
                out.write(row)
                in_header = label != b'END OF HEADER'
                continue
            if label == b'START OF ANTENNA':
                current = []
                keep = False
            current.append(row)
            if label == b'TYPE / SERIAL NO':
                serial = row[20:23]
                if re.fullmatch(rb'[GRECJIS]\d\d', serial):
                    keep = serial.startswith(b'G')
                else:
                    model = row[:20].split()
                    keep = bool(model and model[0].upper() in models)
            elif label == b'END OF ANTENNA':
                if keep:
                    out.writelines(current)
                current = []

def prepare_snx(year, sites, target):
    codes = {site.upper().encode() for site in sites}
    with (GAMP / 'snx' / SNX[year]).open('rb') as inp, target.open('wb') as out:
        block = None
        for line in inp:
            if line.startswith(b'+'):
                block = line.strip()
                if block in (b'+SOLUTION/EPOCHS', b'+SOLUTION/ESTIMATE'):
                    out.write(line)
            elif line.startswith(b'-'):
                if block in (b'+SOLUTION/EPOCHS', b'+SOLUTION/ESTIMATE'):
                    out.write(line)
                block = None
            elif line.startswith(b'%'):
                out.write(line)
            elif block == b'+SOLUTION/EPOCHS' and line[1:5] in codes:
                out.write(line)
            elif block == b'+SOLUTION/ESTIMATE' and line[14:18] in codes:
                if line[7:11] in (b'STAX', b'STAY', b'STAZ'):
                    out.write(line)

def metrics(path, date, nominal, is_sf):
    rows = {}
    with path.open() as stream:
        for line in stream:
            if line.startswith('%'):
                continue
            fields = line.split()
            if len(fields) != 18 or fields[5] != '6':
                raise ValueError(f'Invalid PPP/ENU output row: {line[:120]}')
            time = datetime.strptime(' '.join(fields[:2]), '%Y/%m/%d %H:%M:%S.%f')
            tick = round((time - date).total_seconds() / 30)
            e, n, u = map(float, fields[13:16])
            if not all(math.isfinite(x) for x in (e, n, u)) or tick in rows:
                raise ValueError(f'Invalid or duplicate epoch: {time}')
            rows[tick] = (e * e + n * n, e * e + n * n + u * u)
    streak = 0
    previous = None
    converged = None
    for tick, (h2, xyz2) in sorted(rows.items()):
        if previous is None or tick != previous + 1:
            streak = 0
        ok = xyz2 <= 1.5 ** 2 if is_sf else h2 <= .10 ** 2 and xyz2 <= .20 ** 2
        streak = streak + 1 if ok else 0
        if streak == 10 and converged is None:
            converged = tick - 9
        previous = tick
    return rows, converged, None if converged is None else (converged - nominal) / 2

def solve_case(task):
    year, day, date, site, mode, product, hour, obs, products, stage = task
    sf = (mode == 'SF')
    use_gim = 0 if mode == 'DF_FREE' else 1
    gim_str = '' if mode == 'DF_FREE' else str(ion_path(product, year, day))
    folder = stage / 'solutions' / mode / product
    folder.mkdir(parents=True, exist_ok=True)
    stem = f'{site}_{max(0, hour):02d}'
    pos = folder / (stem + '.pos')
    cfg = folder / (stem + '.toml')
    log = folder / (stem + '.log')
    cfg.write_text(
        ''.join(f'{key} = "{value}"\n' for key, value in
                {**products, 'obs': obs, 'gim': gim_str, 'out': pos}.items()) +
        f'systems = GPS\nref_system = GPS\ngps_bands = {"1" if sf else "1 2"}\n'
        f'min_elev_deg = 7.0\nuse_gim_iono = {use_gim}\nverbose = 1\n'
    )
    record = dict(year=year, doy=day, site=site, mode=mode, product=product,
                  start_hour=max(0, hour), status='failed', valid_epochs=0,
                  convergence_min=None, common_post_epochs=None, post_3d_rmse_m=None)
    try:
        with log.open('wb') as stream:
            proc = subprocess.run([str(ROOT / 'uduc'), str(cfg)], stdout=stream,
                                  stderr=subprocess.STDOUT, timeout=500)
        if proc.returncode != 0:
            if b'No epochs with accepted observations' in log.read_bytes():
                record['status'] = 'no_solution'
            else:
                raise RuntimeError(f'UDUC exit {proc.returncode}')
            return record, {}, None
        rows, when, elapsed = metrics(pos, date, max(0, hour) * 120, sf)
        if not rows:
            raise ValueError('Empty output')
        with pos.open('rb') as inp, gzip.open(pos.with_suffix('.pos.gz'), 'wb', compresslevel=3) as compressed:
            shutil.copyfileobj(inp, compressed)
        pos.unlink()
        log.unlink()
        record.update(status='ok', valid_epochs=len(rows), convergence_min=elapsed)
        return record, rows if sf else {}, when
    except (ValueError, RuntimeError, OSError, subprocess.TimeoutExpired) as error:
        with log.open('a') as stream:
            stream.write(f'\nBatch error: {error}\n')
        return record, {}, None

def run_day(index, output):
    year, day = DAYS[index]
    products = PRODUCTS[year]
    dest = ROOT / output / str(year) / f'{day:03}'
    dest.mkdir(parents=True, exist_ok=True)
    if (dest / 'complete.json').is_file():
        return
    date = datetime(year, 1, 1) + timedelta(days=day - 1)
    initial = json.loads((ORIGINAL / str(year) / f'{day:03}' / 'complete.json').read_text())
    hours = tuple(initial['df_windows_gpst'])
    ranges = [map_range(ion_path(product, year, day), date) for product in products]
    first = max(0, max(a for a, b in ranges))
    last = min(2879, min(b for a, b in ranges))
    sites = [v['site'] for v in json.loads((GAMP / 'stations_20.json').read_text())]
    assert len(sites) == 20 and hours and first < last
    if not all(max(first, h * 120) <= min(last, (h + 6) * 120 - 1) for h in hours):
        raise ValueError(f'Original session schedule conflicts with real-time GIM time coverage: {hours}')
    with tempfile.TemporaryDirectory(prefix=f'uduc-{year}-{day}-', dir=os.environ.get('SLURM_TMPDIR')) as tmp:
        stage = Path(tmp)
        yy = year % 100
        template = f'brdc{day:03}0.{yy:02}n'
        nav = DATA / f'brdc/{year}/{template}'
        if not nav.is_file():
            nav = ION_RUN / f'{year}/{day:03}/Data/brdc/{year}/{template}'
        prepare_nav(nav, stage / 'nav.24p')
        source_clk = GAMP / f'clk/{year}/COD0MGXFIN_{year}{day:03}0000_01D_30S_CLK.clk'
        with source_clk.open('rb') as inp, (stage / 'gps.clk').open('wb') as out:
            header = True
            for row in inp:
                if header or row.startswith(b'AS G'):
                    out.write(row)
                if b'END OF HEADER' in row:
                    header = False
        prepare_snx(year, sites, stage / 'reference.snx')
        prepare_osb(year, day, stage / 'whu.bia')
        sources = {site: DATA / f'rinex/{year}/{day:03}_obs/{site}{day:03}0.{yy:02}o' for site in sites}
        models = set()
        for path in sources.values():
            if path.is_file():
                with path.open('rb') as f:
                    models.add(read_rinex_header(f)[1])
        prepare_antex(models, stage / 'atx.atx')
        shared = {
            'sp3': GAMP / f'sp3/{year}/CODE_{year}_{day:03}.sp3',
            'clk': stage / 'gps.clk',
            'nav': stage / 'nav.24p',
            'atx': stage / 'atx.atx',
            'osb': stage / 'whu.bia',
            'snx': stage / 'reference.snx',
        }
        for value in shared.values():
            if not value.is_file() or not value.stat().st_size:
                raise FileNotFoundError(value)
        tasks = []
        missing = []
        for site, path in sources.items():
            if path.is_file():
                parts = split_obs(path, stage, date, first, last, hours)
                for p, h in itertools.product(products, (-1, *hours)):
                    tasks.append((year, day, date, site, 'SF' if h == -1 else 'DF', p, h, parts[h], shared, stage))
                for h in hours:
                    tasks.append((year, day, date, site, 'DF_FREE', 'NONE', h, parts[h], shared, stage))
            else:
                for p, h in itertools.product(products, (-1, *hours)):
                    missing.append(dict(year=year, doy=day, site=site, mode='SF' if h == -1 else 'DF',
                                        product=p, start_hour=max(0, h), status='missing_obs', valid_epochs=0))
                for h in hours:
                    missing.append(dict(year=year, doy=day, site=site, mode='DF_FREE',
                                        product='NONE', start_hour=h, status='missing_obs', valid_epochs=0))
        with ThreadPoolExecutor(int(os.environ.get('SLURM_CPUS_PER_TASK', '4'))) as pool:
            results = list(pool.map(solve_case, tasks))
        sf_by_site = {}
        for record, rows, when in results:
            if record['mode'] == 'SF':
                sf_by_site.setdefault(record['site'], []).append((record, rows, when))
        for values in sf_by_site.values():
            if len(values) != len(products) or any(x[2] is None for x in values):
                continue
            cutoff = max(x[2] for x in values) + 60
            common = sorted(set.intersection(*(set(x[1]) for x in values)))
            common = [tick for tick in common if tick >= cutoff]
            if len(common) >= 60:
                for record, rows, _ in values:
                    record.update(common_post_epochs=len(common),
                                  post_3d_rmse_m=math.sqrt(sum(rows[t][1] for t in common) / len(common)))
        records = [x[0] for x in results] + missing
        assert len(records) == 20 * (len(products) * (len(hours) + 1) + len(hours))
        with (dest / 'metrics.csv.tmp').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, FIELDS)
            writer.writeheader()
            writer.writerows(records)
        with tarfile.open(dest / 'solutions.tar.tmp', 'w') as archive:
            archive.add(stage / 'solutions', arcname='solutions')
        (dest / 'solutions.tar.tmp').replace(dest / 'solutions.tar')
        (dest / 'metrics.csv.tmp').replace(dest / 'metrics.csv')
        report = {
            'year': year, 'doy': day, 'df_hours': hours,
            'common_start_tick': first, 'common_end_tick': last,
            'products': products, 'osb': 'WUM0MGXFIN' if year == 2024 else 'WHU0MGXRAP',
            'runs': len(records),
            'ok': sum(r['status'] == 'ok' for r in records),
            'no_solution': sum(r['status'] == 'no_solution' for r in records),
            'failed': sum(r['status'] not in ('ok', 'no_solution') for r in records),
        }
        (dest / 'complete.json.tmp').write_text(json.dumps(report, indent=2) + '\n')
        (dest / 'complete.json.tmp').replace(dest / 'complete.json')
        print(json.dumps(report), flush=True)

def quantiles(data):
    if not data:
        return ('', '', '')
    data = sorted(data)
    def q(f):
        v = (len(data) - 1) * f
        i = int(v)
        return data[i] + (v - i) * (data[min(i + 1, len(data) - 1)] - data[i])
    return (q(.25), statistics.median(data), q(.75))

def summarize():
    output = ROOT / 'results'
    output.mkdir(exist_ok=True)
    records = []
    missing = []
    for year, day in DAYS:
        folder = output / str(year) / f'{day:03}'
        if not (folder / 'complete.json').exists():
            missing.append(f'{year}-{day:03}')
            continue
        with (folder / 'metrics.csv').open(newline='') as f:
            records.extend(csv.DictReader(f))
    with (output / 'all_metrics.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, FIELDS)
        writer.writeheader()
        writer.writerows(records)
    with (output / 'summary.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('year', 'mode', 'product', 'planned', 'with_solution', 'converged',
                         'common_post_days', 'q1', 'median', 'q3', 'metric'))
        for year in PRODUCTS:
            grp_free = [r for r in records if r['year'] == str(year) and r['mode'] == 'DF_FREE']
            vals_free = [float(r['convergence_min']) for r in grp_free if r['convergence_min']]
            writer.writerow((year, 'DF_FREE', 'NONE', len(grp_free),
                             sum(r['status'] == 'ok' for r in grp_free),
                             sum(bool(r['convergence_min']) for r in grp_free),
                             '', *quantiles(vals_free), 'convergence_min'))
            for product in PRODUCTS[year]:
                for mode in ('SF', 'DF'):
                    group = [r for r in records if r['year'] == str(year) and r['product'] == product and r['mode'] == mode]
                    measure = 'post_3d_rmse_m' if mode == 'SF' else 'convergence_min'
                    vals = [float(r[measure]) for r in group if r[measure]]
                    writer.writerow((year, mode, product, len(group),
                                     sum(r['status'] == 'ok' for r in group),
                                     sum(bool(r['convergence_min']) for r in group),
                                     len(vals) if mode == 'SF' else '', *quantiles(vals), measure))
    (output / 'coverage.json').write_text(json.dumps({
        'received_days': len(DAYS) - len(missing),
        'missing_days': missing,
        'runs': len(records),
    }, indent=2) + '\n')
    if missing:
        raise SystemExit(f'Missing days: {missing}')

if __name__ == '__main__':
    if sys.argv[1] == 'summary':
        summarize()
    else:
        run_day(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else 'results')
