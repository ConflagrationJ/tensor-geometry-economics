"""Historical design diagnostic, not an investable backtest. See the accompanying design.

Requires Python >=3.10 and numpy. Source returns stay in memory and are never written.
Only use the source as permitted by its data library. No accounts or execution.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import io
import json
import math
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np

LIBRARY = "https://mba.tuck.dartmouth.edu/pages/faculty/Ken.French/"
ARCHIVE = LIBRARY + "data_library_202412_archive.html"
SOURCE = LIBRARY + "ftp_202412/12_Industry_Portfolios_daily_CSV.zip"
SHA256 = "d1571474ee0f6e1ff463f7fccc6c3cca74d6d18d0385b6a24c9c51498b714ea6"
COLUMNS = "NoDur Durbl Manuf Enrgy Chems BusEq Telcm Utils Shops Hlth Money Other".split()
SEED = 20261220
COSTS = (0, 1, 5, 10)


def read_archive(filename=None):
    if filename is not None:
        raw = Path(filename).read_bytes()
    else:
        for k in range(3):
            try:
                with urllib.request.urlopen(SOURCE, timeout=60) as f:
                    raw = f.read(4_000_000)
                break
            except OSError:
                if k == 2:
                    raise
                time.sleep(2 ** k)
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Archive hash differs. Check source/version before treating this as a replication.")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.namelist() != ["12_Industry_Portfolios_Daily.csv"]:
            raise ValueError("unexpected member list")
        rows = z.read(z.namelist()[0]).decode("latin1").splitlines()
    if "202412 CRSP" not in rows[0]:
        raise ValueError("unexpected source date")
    start = [i for i, row in enumerate(rows) if row.strip() == "Average Value Weighted Returns -- Daily"]
    if len(start) != 1:
        raise ValueError("value-weighted table not unique")
    table = csv.reader(rows[start[0] + 1:])
    if [s.strip() for s in next(table)] != ["", *COLUMNS]:
        raise ValueError("unexpected industry order")
    dates, values = [], []
    for parts in table:
        if not parts or not parts[0].strip():
            break
        if len(parts) != 13:
            raise ValueError("bad row")
        date = dt.datetime.strptime(parts[0].strip(), "%Y%m%d").date()
        if dates and date <= dates[-1]:
            raise ValueError("unsorted or duplicate date")
        vector = [float(s) for s in parts[1:]]
        if date.year >= 1990:
            if not all(math.isfinite(v) and v not in (-99.99, -999) for v in vector):
                raise ValueError("missing value in analysis period")
            dates.append(date)
            values.append(vector)
    if dates[0].year != 1990 or dates[-1] != dt.date(2024, 12, 31):
        raise ValueError("archive has unexpected date coverage")
    return np.array(dates, dtype=object), np.array(values, dtype=float)


def split_sample(dates, returns_pct, start, stop):
    mask = np.array([start <= d.year <= stop for d in dates])
    ds, rs = dates[mask], returns_pct[mask]
    signs = np.where(rs[:, :4] >= 0, 1.0, -1.0)
    # Four dates per observation: (t-1, t, t+1, t+2). Dates for P&L are t+2.
    features = np.stack((signs[1:-2], signs[:-3]), axis=2)
    a, b, c, d = features.transpose(1, 0, 2)
    full = (a * c).sum(1) * (b * d).sum(1) / 2
    proxy = a[:, 0] * b[:, 0] * c[:, 0] * d[:, 0]
    phi = np.einsum("ni,nj,nk,nl->nijkl", a, b, c, d).reshape(len(full), 16)
    np.testing.assert_array_equal(full, phi[:, (0, 5, 10, 15)].sum(1) / 2)
    np.testing.assert_array_equal(proxy, phi[:, 0])
    payoff_bps = (rs[3:, 8] - rs[3:, 9]) * 50
    return ds[3:], full, proxy, phi, payoff_bps


def cosine2(a, b):
    return float((a @ b) ** 2 / ((a @ a) * (b @ b)))


def describe(data, slope):
    dates, full, proxy, phi, _ = data
    gram = phi.T @ phi / len(phi)
    eig = np.linalg.eigvalsh(gram)
    return dict(n=len(phi), first_settlement=str(dates[0]), last_settlement=str(dates[-1]),
                raw_q=cosine2(full, proxy),
                centered_q=cosine2(full-full.mean(), proxy-proxy.mean()),
                relative_squared_error=float(np.mean((full-slope*proxy)**2)/np.mean(full**2)),
                gram_min=float(eig[0]), gram_max=float(eig[-1]),
                gram_operator_distance=float(np.abs(eig-1).max()))


def circular_block_interval(a, b, width=21, reps=2000, seed=SEED):
    # Reuse sufficient statistics of circular blocks, truncating the last block.
    rng = np.random.default_rng(seed)
    n = len(a)
    moments = np.stack((a*a, b*b, a*b), axis=1)
    sums = np.vstack((np.zeros(3), np.cumsum(np.vstack((moments, moments[:width])), axis=0)))
    starts = rng.integers(0, n, (reps, math.ceil(n/width)))
    sizes = np.full(starts.shape[1], width, dtype=int)
    sizes[-1] = n - (len(sizes)-1)*width
    ma, mb, mab = (sums[starts+sizes] - sums[starts]).sum(1).T
    stats = mab*mab/(ma*mb)
    return [float(q) for q in np.quantile(stats, [0.025, 0.975])]


def hac_se(series, lag):
    n = len(series)
    x = series - series.mean()
    total = x @ x
    for k in range(1, lag+1):
        total += 2*(1-k/(lag+1))*(x[k:] @ x[:-k])
    return math.sqrt(max(total, 0))/n


def pnl_stats(pnl):
    mean = float(pnl.mean())
    se5, se20 = hac_se(pnl, 5), hac_se(pnl, 20)
    return dict(mean_bp=mean, sd_bp=float(pnl.std(ddof=1)), se5=se5, se20=se20,
                ci5=[mean - 1.96*se5, mean + 1.96*se5])


def orders(train, test, field):
    x = train[field]
    sign = 1 if ((x - x.mean()) @ train[-1]) >= 0 else -1
    params = dict(direction=sign, train_mean=float(x.mean()), train_sd=float(x.std()))
    q = sign * (test[field] - x.mean())/x.std()
    turnover = np.abs(np.diff(q, prepend=0.0))
    turnover[-1] += abs(q[-1])
    pnl0 = q * test[-1]
    return params, q, turnover, pnl0


def run(archive=None):
    dates, rs = read_archive(archive)
    train, test = (split_sample(dates, rs, *pair) for pair in ((1990, 2009), (2010, 2024)))
    assert train[0][-1] < test[0][0]
    slope = (train[1] @ train[2]) / (train[2] @ train[2])
    output = {
        "meta": {"source": SOURCE, "archive": ARCHIVE, "sha256": SHA256,
                 "conditions": LIBRARY+"data_library.html", "numpy": np.__version__,
                 "python": sys.version.split()[0], "seed": SEED,
                 "disclaimer": "Retrospective diagnostic. Not a point-in-time trading simulation."},
        "theory": {"uniform_product_q": .25, "zero_width_bound": 2**(-math.sqrt(2))},
        "train": describe(train, slope), "holdout": describe(test, slope),
        "slope_through_origin": float(slope),
        "holdout_raw_q_bootstrap95": circular_block_interval(test[1], test[2]),
        "rule_parameters": {}, "settlements": {}
    }
    series = {}
    for j, name in ((1, "T"), (2, "R")):
        fit, q, turnover, gross = orders(train, test, j)
        output["rule_parameters"][name] = {**fit, "test_rms": float(np.sqrt(np.mean(q*q))),
                                          "mean_turnover": float(turnover.mean())}
        series[name] = {k: gross - k*turnover for k in COSTS}
    series["T_minus_R"] = {k: series["T"][k]-series["R"][k] for k in COSTS}
    for start, stop in [(2010,2024), (2010,2014), (2015,2019), (2020,2024)]:
        idx = np.array([start <= d.year <= stop for d in test[0]])
        row = {name:{str(k):pnl_stats(pnl[idx]) for k, pnl in rules.items()}
               for name, rules in series.items()}
        row.update(n=int(idx.sum()), raw_q=cosine2(test[1][idx], test[2][idx]))
        output["settlements"][f"{start}-{stop}"] = row
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Optional local copy of the pinned, unaltered zip.")
    parser.add_argument("--out", type=Path, help="Aggregate JSON only. Defaults to stdout.")
    args = parser.parse_args()
    result = json.dumps(run(args.archive), ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if args.out:
        args.out.write_text(result, encoding="utf-8")
    else:
        print(result, end="")

