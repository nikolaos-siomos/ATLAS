import numpy as np
import xarray as xr


def quicklook_normalization_max(y_vals, x_vals, settings):
    """Use the largest temporal mean + 2 std of the vertically smoothed signal.

    Only window centers in y_max_zone contribute. Prefix sums cover the zone
    and its smoothing margins within the selected NumPy plotting slice.
    """
    if not isinstance(y_vals, np.ndarray) or not isinstance(x_vals, np.ndarray):
        raise TypeError("Quicklook normalization requires the selected NumPy plotting slice.")
    if y_vals.ndim != 2 or x_vals.ndim != 1 or y_vals.shape[1] != x_vals.size:
        raise ValueError("Expected quicklook signal (time, bins) and coordinate (bins,).")

    zone = settings["y_max_zone"]
    if zone is None or len(zone) != 2 or zone[1] < zone[0]:
        raise ValueError("y_max_zone must contain ordered lower and upper bounds.")
    window = settings.get("smoothing_window")
    if window is None:
        # Compatibility for callers supplying a zone without smoothing settings.
        in_zone = np.isfinite(x_vals) & (x_vals >= zone[0]) & (x_vals <= zone[1])
        values = y_vals[:, in_zone]
        return _temporal_reference_max(values, np.isfinite(values))

    widths = np.atleast_1d(window).astype(float)
    if not np.all(np.isfinite(widths)) or np.any(widths <= 0):
        raise ValueError("A positive finite smoothing_window is required for quicklook normalization.")

    dy = _coord_step(x_vals)
    start, stop = _limits_to_slice(x_vals, settings.get("smoothing_range"))
    centers = np.arange(start, stop)
    in_zone = np.isfinite(x_vals[centers]) & (x_vals[centers] >= zone[0]) & (x_vals[centers] <= zone[1])

    if isinstance(window, list):
        # Same interpolation and truncation rules as sliding_average_2D.
        first = max(int(window[0] / (2.0 * dy)), 0)
        last = max(int(window[-1] / (2.0 * dy)), 0)
        if settings.get("smooth_exponential", False):
            half = np.logspace(np.log2(max(first, 1)), np.log2(max(last, 1)), stop - start, base=2).astype(int)
        else:
            half = np.linspace(first, last, stop - start).astype(int)
    else:
        half = np.full(stop - start, _as_odd_window(float(window) / dy) // 2, dtype=int)

    centers, half = centers[in_zone], half[in_zone]
    left, right = centers - half, centers + half + 1
    complete = (left >= 0) & (right <= x_vals.size)
    left, right = left[complete], right[complete]
    if left.size == 0:
        return 1.0

    lo, hi = int(left.min()), int(right.max())
    values = y_vals[:, lo:hi]
    finite = np.isfinite(values) & np.isfinite(x_vals[None, lo:hi])
    sums = np.empty((values.shape[0], values.shape[1] + 1), dtype=float)
    counts = np.empty(sums.shape, dtype=np.int64)
    sums[:, 0] = 0.0
    counts[:, 0] = 0
    np.cumsum(np.where(finite, values, 0.0), axis=1, out=sums[:, 1:])
    np.cumsum(finite, axis=1, dtype=np.int64, out=counts[:, 1:])

    left, right = left - lo, right - lo
    widths = right - left
    valid = counts[:, right] - counts[:, left] == widths
    means = (sums[:, right] - sums[:, left]) / widths
    return _temporal_reference_max(means, valid & np.isfinite(means))


def _temporal_reference_max(values, finite):
    usable_bins = finite.any(axis=0)
    if not usable_bins.any():
        return 1.0

    if not usable_bins.all():
        values, finite = values[:, usable_bins], finite[:, usable_bins]
    mean = np.mean(values, axis=0, dtype=np.float64, where=finite)
    std = np.std(values, axis=0, dtype=np.float64, where=finite)
    reference = mean + 2.0 * std
    maximum = float(np.max(reference, where=np.isfinite(reference), initial=0.0))
    return maximum if maximum > 0.0 else 1.0


def _dataarray_template(value):
    """Return xarray metadata needed to rebuild an output, or None."""
    if not isinstance(value, xr.DataArray):
        return None

    return {
        "dims": value.dims,
        "coords": value.coords,
        "attrs": value.attrs.copy(),
        "name": value.name,
    }


def _restore_dataarray(values, template):
    """Restore DataArray metadata without affecting NumPy-only behavior."""
    if template is None:
        return values

    return xr.DataArray(
        values,
        dims=template["dims"],
        coords=template["coords"],
        attrs=template["attrs"],
        name=template["name"],
    )


def _to_numpy_copy(a, name):
    if isinstance(a, xr.DataArray):
        return a.copy(deep=True).values
    if isinstance(a, np.ndarray):
        return np.copy(a)
    raise TypeError(f"Unsupported type for {name}: {type(a)}")


def _check_err_type(err_type):
    if err_type not in ["sem", "std"]:
        raise ValueError(
            "Error type provided is not understood. "
            "Please select one of: sem, std"
        )


def _as_odd_window(win):
    if not np.isfinite(win):
        raise ValueError(f"Smoothing window must be finite. Got: {win}")

    win = int(win)

    if win < 1:
        win = 1

    if win % 2 == 0:
        win += 1

    return win


def _coord_step(vals):
    """
    Estimate the coordinate spacing from finite adjacent coordinate pairs.

    Some channels can have NaNs at the beginning/end of their vertical scale
    after overlap between channel-specific bins is applied.  The smoothing
    window must still be calculated from the valid part of the coordinate
    without changing the original array length.
    """

    vals = np.asarray(vals, dtype=float)

    if vals.size < 2:
        raise ValueError("Coordinate array must contain at least two points.")

    finite_pair = np.isfinite(vals[:-1]) & np.isfinite(vals[1:])

    if not np.any(finite_pair):
        raise ValueError(
            "Coordinate array must contain at least one adjacent finite pair "
            "to calculate the smoothing step."
        )

    dvals = np.diff(vals)[finite_pair]
    dvals = dvals[np.isfinite(dvals) & (dvals != 0.0)]

    if dvals.size == 0:
        raise ValueError(
            "Coordinate array has no finite non-zero adjacent spacing."
        )

    step = np.nanmedian(np.abs(dvals))

    if not np.isfinite(step) or step <= 0.0:
        raise ValueError(f"Invalid coordinate step calculated: {step}")

    return step


def _limits_to_slice(vals, lims):
    """
    Convert physical limits to a clipped half-open slice [s_bin:e_bin).

    Limits outside the coordinate range are allowed.
    If there is no overlap with the signal, an empty slice is returned.
    NaN coordinate values are ignored for the limit search, while the returned
    indices still refer to the original unsliced arrays.
    """

    vals = np.asarray(vals, dtype=float)

    if lims is None or len(lims) == 0:
        finite = np.isfinite(vals)
        if not np.any(finite):
            return 0, 0
        inds = np.where(finite)[0]
        return inds[0], inds[-1] + 1

    lo = min(lims[0], lims[-1])
    hi = max(lims[0], lims[-1])

    mask = np.isfinite(vals) & (vals >= lo) & (vals <= hi)

    if not np.any(mask):
        return 0, 0

    inds = np.where(mask)[0]

    return inds[0], inds[-1] + 1

def _rolling_mean_std_1d_left_partial_right_required(y, win):
    y = np.asarray(y, dtype=float)
    win = _as_odd_window(win)
    buf = win // 2

    avg = np.full(y.shape, np.nan, dtype=float)
    std = np.full(y.shape, np.nan, dtype=float)
    count = np.zeros(y.shape, dtype=float)

    n_bins = y.size

    finite = np.isfinite(y)
    y0 = np.where(finite, y, 0.0)

    c_count = np.concatenate(([0.0], np.cumsum(finite.astype(float))))
    c_sum = np.concatenate(([0.0], np.cumsum(y0)))
    c_sum2 = np.concatenate(([0.0], np.cumsum(y0 ** 2)))

    for i in range(n_bins):
        lo = max(0, i - buf)
        hi = i + buf + 1

        if hi > n_bins:
            continue

        n = c_count[hi] - c_count[lo]

        count[i] = n

        if n == 0:
            continue

        s = c_sum[hi] - c_sum[lo]
        s2 = c_sum2[hi] - c_sum2[lo]

        mean = s / n
        var = s2 / n - mean ** 2

        if var < 0.0:
            var = 0.0

        avg[i] = mean
        std[i] = np.sqrt(var)

    return avg, std, count


def _rolling_mean_std_2d_left_partial_right_required(z, win):
    z = np.asarray(z, dtype=float)
    win = _as_odd_window(win)
    buf = win // 2

    avg = np.full(z.shape, np.nan, dtype=float)
    std = np.full(z.shape, np.nan, dtype=float)
    count = np.zeros(z.shape, dtype=float)

    n_bins = z.shape[1]

    finite = np.isfinite(z)
    z0 = np.where(finite, z, 0.0)

    c_count = np.concatenate(
        [np.zeros((z.shape[0], 1)), np.cumsum(finite.astype(float), axis=1)],
        axis=1,
    )
    c_sum = np.concatenate(
        [np.zeros((z.shape[0], 1)), np.cumsum(z0, axis=1)],
        axis=1,
    )
    c_sum2 = np.concatenate(
        [np.zeros((z.shape[0], 1)), np.cumsum(z0 ** 2, axis=1)],
        axis=1,
    )

    for i in range(n_bins):
        lo = max(0, i - buf)
        hi = i + buf + 1

        if hi > n_bins:
            continue

        n = c_count[:, hi] - c_count[:, lo]

        count[:, i] = n

        valid = n > 0

        if not np.any(valid):
            continue

        s = c_sum[:, hi] - c_sum[:, lo]
        s2 = c_sum2[:, hi] - c_sum2[:, lo]

        mean = np.full(z.shape[0], np.nan, dtype=float)
        var = np.full(z.shape[0], np.nan, dtype=float)

        mean[valid] = s[valid] / n[valid]
        var[valid] = s2[valid] / n[valid] - mean[valid] ** 2
        var[valid] = np.maximum(var[valid], 0.0)

        avg[:, i] = mean
        std[:, i] = np.sqrt(var)

    return avg, std, count


def sliding_average_1D_fast(
        y_vals, x_vals, x_sm_lims, x_sm_win,
        expo=None, err_type="sem"):

    _check_err_type(err_type)

    output_template = _dataarray_template(y_vals)

    x_vals = _to_numpy_copy(x_vals, "x_vals")
    y_vals = _to_numpy_copy(y_vals, "y_vals").astype(float)

    dx = _coord_step(x_vals)

    win = _as_odd_window(x_sm_win / dx)

    s_bin, e_bin = _limits_to_slice(x_vals, x_sm_lims)

    y_avg = np.copy(y_vals).astype(float)
    y_err = np.full(y_vals.shape, np.nan, dtype=float)

    if s_bin >= e_bin:
        return (
            _restore_dataarray(y_avg, output_template),
            _restore_dataarray(y_err, output_template),
        )

    avg_all, std_all, count_all = _rolling_mean_std_1d_left_partial_right_required(
        y_vals,
        win=win,
    )

    y_avg[s_bin:e_bin] = avg_all[s_bin:e_bin]

    if err_type == "sem":
        with np.errstate(divide="ignore", invalid="ignore"):
            y_err[s_bin:e_bin] = (
                std_all[s_bin:e_bin] / np.sqrt(count_all[s_bin:e_bin])
            )
    elif err_type == "std":
        y_err[s_bin:e_bin] = std_all[s_bin:e_bin]

    return (
        _restore_dataarray(y_avg, output_template),
        _restore_dataarray(y_err, output_template),
    )


def sliding_average_2D_fast(
        z_vals, y_vals, y_sm_lims, y_sm_win,
        expo=None, err_type="sem", require_full_window=False):

    _check_err_type(err_type)

    output_template = _dataarray_template(z_vals)

    z_vals = _to_numpy_copy(z_vals, "z_vals").astype(float)
    y_vals = _to_numpy_copy(y_vals, "y_vals")

    # Strict mode also treats missing vertical coordinates as unavailable bins.
    if require_full_window:
        z_vals[:, ~np.isfinite(y_vals)] = np.nan

    dy = _coord_step(y_vals)

    win = _as_odd_window(y_sm_win / dy)

    s_bin, e_bin = _limits_to_slice(y_vals, y_sm_lims)

    z_avg = np.copy(z_vals).astype(float)
    z_err = np.full(z_vals.shape, np.nan, dtype=float)

    if s_bin >= e_bin:
        return (
            _restore_dataarray(z_avg, output_template),
            _restore_dataarray(z_err, output_template),
        )

    avg_all, std_all, count_all = _rolling_mean_std_2d_left_partial_right_required(
        z_vals,
        win=win,
    )

    if require_full_window:
        incomplete = count_all != win
        avg_all[incomplete] = np.nan
        std_all[incomplete] = np.nan

    z_avg[:, s_bin:e_bin] = avg_all[:, s_bin:e_bin]

    if err_type == "sem":
        with np.errstate(divide="ignore", invalid="ignore"):
            z_err[:, s_bin:e_bin] = (
                std_all[:, s_bin:e_bin] / np.sqrt(count_all[:, s_bin:e_bin])
            )
    elif err_type == "std":
        z_err[:, s_bin:e_bin] = std_all[:, s_bin:e_bin]

    return (
        _restore_dataarray(z_avg, output_template),
        _restore_dataarray(z_err, output_template),
    )


def sliding_average_2D_bin_fast(
        z_vals, y_vals, y_sm_lims, y_sm_win,
        expo=None, err_type="sem"):

    _check_err_type(err_type)

    output_template = _dataarray_template(z_vals)

    z_vals = _to_numpy_copy(z_vals, "z_vals").astype(float)
    y_vals = _to_numpy_copy(y_vals, "y_vals")

    win = _as_odd_window(y_sm_win)

    s_bin = int(y_sm_lims[0])
    e_bin = int(y_sm_lims[1])

    s_bin = max(s_bin, 0)
    e_bin = min(e_bin, z_vals.shape[1])

    z_avg = np.copy(z_vals).astype(float)
    z_err = np.full(z_vals.shape, np.nan, dtype=float)

    if s_bin >= e_bin:
        return (
            _restore_dataarray(z_avg, output_template),
            _restore_dataarray(z_err, output_template),
        )

    avg_all, std_all, count_all = _rolling_mean_std_2d_left_partial_right_required(
        z_vals,
        win=win,
    )

    z_avg[:, s_bin:e_bin] = avg_all[:, s_bin:e_bin]

    if err_type == "sem":
        with np.errstate(divide="ignore", invalid="ignore"):
            z_err[:, s_bin:e_bin] = (
                std_all[:, s_bin:e_bin] / np.sqrt(count_all[:, s_bin:e_bin])
            )
    elif err_type == "std":
        z_err[:, s_bin:e_bin] = std_all[:, s_bin:e_bin]

    return (
        _restore_dataarray(z_avg, output_template),
        _restore_dataarray(z_err, output_template),
    )

def sliding_average_1D(
        y_vals, x_vals, x_sm_lims, x_sm_win,
        expo=False, err_type="sem"):

    _check_err_type(err_type)

    output_template = _dataarray_template(y_vals)

    x_vals = _to_numpy_copy(x_vals, "x_vals")
    y_vals = _to_numpy_copy(y_vals, "y_vals").astype(float)

    dx = _coord_step(x_vals)

    s_bin, e_bin = _limits_to_slice(x_vals, x_sm_lims)

    y_vals_sm = np.copy(y_vals).astype(float)
    y_vals_err = np.full(y_vals.shape, np.nan, dtype=float)

    if s_bin >= e_bin:
        return (
            _restore_dataarray(y_vals_sm, output_template),
            _restore_dataarray(y_vals_err, output_template),
        )

    s_ihwin = int(x_sm_win[0] / (2.0 * dx))
    e_ihwin = int(x_sm_win[-1] / (2.0 * dx))

    s_ihwin = max(s_ihwin, 0)
    e_ihwin = max(e_ihwin, 0)

    if expo:
        # logspace cannot start from zero
        s_log = max(s_ihwin, 1)
        e_log = max(e_ihwin, 1)

        ihwins = np.logspace(
            np.log2(s_log),
            np.log2(e_log),
            e_bin - s_bin,
            base=2,
        )
    else:
        ihwins = np.linspace(
            s_ihwin,
            e_ihwin,
            e_bin - s_bin,
        )

    n_bins = y_vals.size

    for n, i in enumerate(range(s_bin, e_bin)):
        ihwin = int(ihwins[n])

        lo = max(0, i - ihwin)
        hi = i + ihwin + 1

        # Upper side must be complete.
        if hi > n_bins:
            y_vals_sm[i] = np.nan
            y_vals_err[i] = np.nan
            continue

        window = y_vals[lo:hi]

        finite = np.isfinite(window)
        n_finite = np.count_nonzero(finite)

        if n_finite == 0:
            y_vals_sm[i] = np.nan
            y_vals_err[i] = np.nan
            continue

        y_vals_sm[i] = np.nanmean(window)

        if err_type == "sem":
            y_vals_err[i] = np.nanstd(window) / np.sqrt(n_finite)
        elif err_type == "std":
            y_vals_err[i] = np.nanstd(window)

    return (
        _restore_dataarray(y_vals_sm, output_template),
        _restore_dataarray(y_vals_err, output_template),
    )

def sliding_average_2D(
        z_vals, y_vals, y_sm_lims, y_sm_win,
        expo=False, err_type="sem", require_full_window=False):

    _check_err_type(err_type)

    output_template = _dataarray_template(z_vals)

    z_vals = _to_numpy_copy(z_vals, "z_vals").astype(float)
    y_vals = _to_numpy_copy(y_vals, "y_vals")

    # Strict mode also treats missing vertical coordinates as unavailable bins.
    if require_full_window:
        z_vals[:, ~np.isfinite(y_vals)] = np.nan

    dy = _coord_step(y_vals)

    s_bin, e_bin = _limits_to_slice(y_vals, y_sm_lims)

    z_vals_sm = np.copy(z_vals).astype(float)
    z_vals_err = np.full(z_vals.shape, np.nan, dtype=float)

    if s_bin >= e_bin:
        return (
            _restore_dataarray(z_vals_sm, output_template),
            _restore_dataarray(z_vals_err, output_template),
        )

    s_ihwin = int(y_sm_win[0] / (2.0 * dy))
    e_ihwin = int(y_sm_win[-1] / (2.0 * dy))

    s_ihwin = max(s_ihwin, 0)
    e_ihwin = max(e_ihwin, 0)

    if expo:
        # logspace cannot start from zero
        s_log = max(s_ihwin, 1)
        e_log = max(e_ihwin, 1)

        ihwins = np.logspace(
            np.log2(s_log),
            np.log2(e_log),
            e_bin - s_bin,
            base=2,
        )
    else:
        ihwins = np.linspace(
            s_ihwin,
            e_ihwin,
            e_bin - s_bin,
        )

    n_bins = z_vals.shape[1]

    for n, i in enumerate(range(s_bin, e_bin)):
        ihwin = int(ihwins[n])

        lo = max(0, i - ihwin)
        hi = i + ihwin + 1

        # Upper side must be complete.
        if hi > n_bins or (require_full_window and i - ihwin < 0):
            z_vals_sm[:, i] = np.nan
            z_vals_err[:, i] = np.nan
            continue

        window = z_vals[:, lo:hi]

        finite_count = np.sum(np.isfinite(window), axis=1)
        valid = (finite_count == 2 * ihwin + 1) if require_full_window else (finite_count > 0)

        z_vals_sm[:, i] = np.nan
        z_vals_err[:, i] = np.nan

        if not np.any(valid):
            continue

        z_vals_sm[valid, i] = np.nanmean(window[valid, :], axis=1)

        if err_type == "sem":
            z_vals_err[valid, i] = (
                np.nanstd(window[valid, :], axis=1)
                / np.sqrt(finite_count[valid])
            )
        elif err_type == "std":
            z_vals_err[valid, i] = np.nanstd(window[valid, :], axis=1)

    if require_full_window:
        return (
            _restore_dataarray(z_vals_sm, output_template),
            _restore_dataarray(z_vals_err, output_template),
        )
    return z_vals_sm, z_vals_err
