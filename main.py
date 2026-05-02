#!/usr/bin/env python3

# {{{ Bootstrap — imports, backend selection, locale, style

import argparse
import contextlib
import csv
import datetime as dt
import functools
import importlib
import locale
import math
import sys
import tomllib
from typing import Any, cast

import matplotlib
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import mplcursors
import numpy as np
from scipy.signal import savgol_filter

# Only load the GTK backend when actually showing plots; Agg works fine for save-only.
_pre = argparse.ArgumentParser(add_help=False)
_pre.add_argument("--no-show", action="store_true")
_no_show = _pre.parse_known_args()[0].no_show

if _no_show:
    matplotlib.use("Agg")
else:
    for _backend in ("GTK4Agg", "GTK3Agg"):
        try:
            importlib.import_module(f"matplotlib.backends.backend_{_backend.lower()}")
            matplotlib.use(_backend)
            break
        except ImportError:
            continue

# GTK init (triggered by the first figure creation) changes LC_TIME; keep English for strptime.
locale.setlocale(locale.LC_TIME, "C")

plt.style.use("seaborn-v0_8-whitegrid")
plt.rcParams.update(
    {
        "font.size": 12,
        "axes.titlesize": 14,
        "axes.labelsize": 12,
        "legend.fontsize": 11,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
    }
)

# }}}

# {{{ Data loading — config, measurements, WHO CSV


def combine_weight_length_data(app_data):
    """Combine weight and length data for weight-for-length analysis."""
    for key in ("weight", "length"):
        if not app_data or key not in app_data:
            print(
                f"Error: Missing '{key}' data required for weight-for-length analysis"
            )
            sys.exit(1)
    weight_dict = {
        dt.datetime.strptime(date, "%d %b %Y"): weight
        for date, weight in app_data["weight"]
    }
    length_dict = {
        dt.datetime.strptime(date, "%d %b %Y"): length
        for date, length in app_data["length"]
    }
    combined = []
    skipped = []
    for date, length in sorted(length_dict.items()):
        if date in weight_dict:
            combined.append((length, weight_dict[date]))
        else:
            skipped.append(date.strftime("%d %b %Y"))
    if skipped:
        print(
            f"Warning: No matching weight for length dates: {', '.join(skipped)} (skipped)"
        )
    return combined


def load_config(path):
    try:
        with open(path, "rb") as f:
            raw = tomllib.load(f)
    except FileNotFoundError:
        print(f"Error: Config file not found: '{path}'")
        sys.exit(1)
    except tomllib.TOMLDecodeError as e:
        print(f"Error: Invalid TOML in '{path}': {e}")
        sys.exit(1)

    def _parse(section):
        entries = raw.get(section, [])
        if not isinstance(entries, list):
            print(f"Error: '{section}' in config must be an array of inline tables")
            sys.exit(1)
        result = []
        for i, e in enumerate(entries):
            if not isinstance(e, dict):
                print(f"Error: Entry {i} in '{section}' must be an inline table")
                sys.exit(1)
            entry = cast(dict[str, Any], e)
            missing = [k for k in ("date", "value") if k not in entry]
            if missing:
                print(f"Error: Entry {i} in '{section}' missing field(s): {missing}")
                sys.exit(1)
            result.append((entry["date"], entry["value"]))
        return result

    return {
        "name": raw.get("name", ""),
        "sex": raw.get("sex", ""),
        "weight": _parse("weight"),
        "length": _parse("length"),
        "circumference": _parse("circumference"),
    }


# }}}

# {{{ Constants — metrics, percentile mappings, colours

SEX_DIR = {"boys": "Boys", "girls": "Girls"}
_SEX_ALIASES = {"boy": "boys", "male": "boys", "girl": "girls", "female": "girls"}


def _normalize_sex(sex):
    return _SEX_ALIASES.get(sex, sex)


METRICS = {
    "weight": {
        "csv_file": "WHO-{sex}-Weight-for-age-Percentiles.csv",
        "data_key": "weight",
        "unit": "g",
        "ylabel": "Weight [g]",
        "title": "Weight for age",
        "scale": 1000,
        "index_type": "age",
    },
    "length": {
        "csv_file": "WHO-{sex}-Length-for-age-Percentiles.csv",
        "data_key": "length",
        "unit": "cm",
        "ylabel": "Length [cm]",
        "title": "Length for age",
        "scale": 1,
        "index_type": "age",
    },
    "head": {
        "csv_file": "WHO-{sex}-Head-Circumference-for-age-Percentiles.csv",
        "data_key": "circumference",
        "unit": "cm",
        "ylabel": "Head circumference [cm]",
        "title": "Head circumference for age",
        "scale": 1,
        "index_type": "age",
    },
    "weight-for-length": {
        "csv_file": "WHO-{sex}-Weight-for-length-Percentiles.csv",
        "data_key": None,
        "unit": "g",
        "ylabel": "Weight [g]",
        "xlabel": "Length [cm]",
        "title": "Weight for length",
        "scale": 1000,
        "index_type": "length",
    },
}

_METRIC_ORDER = list(METRICS.keys())

_DEFAULT_PERCENTILES = [2, 3, 5, 10, 25, 50, 75, 90, 95, 97, 98]

_FORECAST_DAYS = (7, 14, 28)
_WEEKS_PER_MONTH = 365.25 / 7 / 12


def _parse_percentiles(arg):
    if arg is None:
        return list(_DEFAULT_PERCENTILES), False
    valid = set(_DEFAULT_PERCENTILES)
    try:
        requested = [int(p.strip()) for p in arg.split(",")]
    except ValueError:
        print(f"Error: Invalid percentile format: '{arg}'")
        print("Loading all, showing the closest.")
        return list(_DEFAULT_PERCENTILES), False
    invalid = set(requested) - valid
    if invalid:
        print(f"Warning: Ignoring invalid percentiles: {sorted(invalid)}")
    filtered = [p for p in requested if p in valid]
    if not filtered:
        print("Error: No valid percentiles given. Loading all, showing the closest.")
        return list(_DEFAULT_PERCENTILES), False
    return filtered, True


def _resolve_csv(template, sex):
    return f"who-data/{template.format(sex=SEX_DIR[sex])}"


def _name_prefix(config):
    name = config.get("name", "")
    return f"{name}, " if name else ""


_PERCENTILE_MAP = {
    2: "2nd (2.3rd)",
    3: "2nd (2.3rd)",
    5: "5th",
    10: "10th",
    25: "25th",
    50: "50th",
    75: "75th",
    90: "90th",
    95: "95th",
    97: "98th (97.7th)",
    98: "98th (97.7th)",
}

_WHO_COLUMNS = list(dict.fromkeys(_PERCENTILE_MAP.values()))

_PERCENTILE_COLORS = {
    2: "red",
    3: "red",
    5: "orange",
    10: "magenta",
    25: "green",
    50: "blue",
    75: "cyan",
    90: "purple",
    95: "brown",
    97: "pink",
    98: "pink",
}


# }}}

# {{{ Interactive helpers — legend, hover, navigation


def _set_window_title(fig, title):
    with contextlib.suppress(AttributeError):
        fig.canvas.manager.set_window_title(title)


def _setup_interactive_legend(fig, ax, artists):
    leg = ax.legend(fancybox=True, shadow=True)
    handle_to_artist = dict(zip(leg.legend_handles, artists, strict=False))
    for handle in leg.legend_handles:
        handle.set_picker(5)
        handle.set_visible(
            True
        )  # PathCollection handles with visible=False break contains()
        artist = handle_to_artist.get(handle)
        if artist is not None and not artist.get_visible():
            handle.set_alpha(0.2)

    def on_pick(event):
        artist = handle_to_artist.get(event.artist)
        if artist is not None:
            vis = not artist.get_visible()
            artist.set_visible(vis)
            event.artist.set_alpha(1.0 if vis else 0.2)
            fig.canvas.draw_idle()

    return fig.canvas.mpl_connect("pick_event", on_pick)


def _setup_hover(artists, formatter):
    cursor = mplcursors.cursor(artists, hover=True)

    @cursor.connect("add")
    def on_add(sel):
        x, y = sel.target
        sel.annotation.set_text(formatter(x, y))
        sel.annotation.get_bbox_patch().set_alpha(0.85)
        sel.annotation.get_bbox_patch().set_boxstyle("round,pad=0.4")

    return cursor


def _find_closest_percentiles(
    percentiles, all_percentiles, interp_x, who_x, measured_y
):
    errors = []
    for p in percentiles:
        col_key = _PERCENTILE_MAP.get(p)
        if col_key and col_key in all_percentiles:
            perc_interp = np.interp(interp_x, who_x, all_percentiles[col_key])
            err = np.mean(np.abs(perc_interp - measured_y))
            errors.append((err, p))
    errors.sort()
    return {p for _, p in errors[:2]}


def _setup_navigation(fig, metric_name, redraw_fn):
    """Bind arrow keys to in-place metric navigation. Returns event cid for cleanup."""
    if redraw_fn is None:
        return None
    current_idx = _METRIC_ORDER.index(metric_name)

    def on_key(event):
        if event.key in ("right", "tab"):
            redraw_fn(_METRIC_ORDER[(current_idx + 1) % len(_METRIC_ORDER)])
        elif event.key == "left":
            redraw_fn(_METRIC_ORDER[(current_idx - 1) % len(_METRIC_ORDER)])

    return fig.canvas.mpl_connect("key_press_event", on_key)


@functools.cache
def load_who_percentiles_by_age(csv_file, max_weeks=26, scale=1):
    """Load WHO percentiles from a CSV file (by age) and interpolate to weekly values."""
    months = []
    percentiles = {key: [] for key in _WHO_COLUMNS}
    with open(csv_file, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            month = int(row["Month"])
            if month <= math.ceil(max_weeks / _WEEKS_PER_MONTH):
                months.append(month)
                for key in _WHO_COLUMNS:
                    percentiles[key].append(float(row[key]))

    if not months:
        raise ValueError(
            f"No data with Month <= {max_weeks / _WEEKS_PER_MONTH:.1f} found in '{csv_file}'"
        )
    weeks_from_months = np.array(months) * _WEEKS_PER_MONTH
    weeks = np.arange(0, max_weeks + 1)

    interpolated = {}
    for key, values in percentiles.items():
        interpolated[key] = np.interp(weeks, weeks_from_months, values) * scale

    return weeks, interpolated


@functools.cache
def load_who_percentiles_by_length(csv_file, scale=1):
    """Load WHO percentiles from a CSV file (by length)."""
    lengths = []
    percentiles_lists: dict[str, list[float]] = {key: [] for key in _WHO_COLUMNS}
    with open(csv_file, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            length = float(row["Length"])
            if 45 <= length <= 70:  # Relevant range for newborns
                lengths.append(length)
                for key in _WHO_COLUMNS:
                    percentiles_lists[key].append(float(row[key]) * scale)

    if not lengths:
        raise ValueError(f"No data in length range 45–70 cm found in '{csv_file}'")
    percentiles: dict[str, np.ndarray] = {
        key: np.array(percentiles_lists[key]) for key in _WHO_COLUMNS
    }

    return np.array(lengths), percentiles


# }}}

# {{{ Plotting — plot_metric, plot_age_based_metric, plot_weight_for_length


def plot_metric(
    metric_name="weight",
    sex="boys",
    save_plot=True,
    percentiles=None,
    explicit_percentiles=False,
    app_data=None,
    fig=None,
    ax=None,
    redraw_fn=None,
):
    """Render the given metric into fig/ax. Returns (nav_cid, legend_cid, cursor)."""
    sex = _normalize_sex(sex)
    config = dict(METRICS[metric_name])
    config["csv_file"] = _resolve_csv(config["csv_file"], sex)
    config["sex"] = sex
    config["name"] = app_data.get("name", "") if app_data else ""

    if config["index_type"] == "length":
        data = combine_weight_length_data(app_data)
    else:
        assert app_data is not None, f"app_data required for metric '{metric_name}'"
        data = app_data[config["data_key"]]

    if not data:
        print(f"Error: No data available for metric '{metric_name}'")
        sys.exit(1)

    if percentiles is None:
        percentiles = list(_DEFAULT_PERCENTILES)

    if config["index_type"] == "length":
        return plot_weight_for_length(
            config,
            data,
            metric_name,
            save_plot,
            percentiles,
            explicit_percentiles,
            fig,
            ax,
            redraw_fn,
        )
    else:
        return plot_age_based_metric(
            config,
            data,
            metric_name,
            save_plot,
            percentiles,
            explicit_percentiles,
            fig,
            ax,
            redraw_fn,
        )


def plot_age_based_metric(
    config,
    data,
    metric_name,
    save_plot,
    percentiles,
    explicit_percentiles,
    fig,
    ax,
    redraw_fn,
):
    """Render age-based metrics (weight, length, head circumference) into fig/ax."""
    dates = np.array([dt.datetime.strptime(d, "%d %b %Y") for d, _ in data])
    values = np.array([v for _, v in data])
    days = np.array([(d - dates[0]).days for d in dates])
    max_weeks = int(np.ceil((days[-1] + 28) / 7))

    weeks, all_percentiles = load_who_percentiles_by_age(
        config["csv_file"], max_weeks=max_weeks, scale=config["scale"]
    )

    n_points = min(21, len(days))
    if len(days) >= 2:
        m, b = np.polyfit(days[-n_points:], values[-n_points:], 1)
        f_linear = np.poly1d((m, b))
    else:
        f_linear = np.poly1d([0, values[0]])

    if len(values) >= 3:
        # savgol requires odd window: use len-1 when len is even, else len itself; cap at 9
        window = min(len(values) - 1 if len(values) % 2 == 0 else len(values), 9)
        smooth_values = savgol_filter(values, window_length=window, polyorder=2)
    else:
        smooth_values = values
        window = len(values)

    if len(days) >= 4:
        p = np.polyfit(days, smooth_values, 3)
        f_quad = np.poly1d(p)
    else:
        f_quad = f_linear

    last_day = days[-1]
    future_days = np.arange(0, last_day + 4 * 7 + 1)
    future_values_linear = f_linear(future_days)
    future_values_quad = f_quad(future_days)

    forecast_offsets = np.array([last_day + d for d in _FORECAST_DAYS])
    preds_lin = f_linear(forecast_offsets)
    preds_quad = f_quad(forecast_offsets)
    forecast_dates = [dates[-1] + dt.timedelta(days=d) for d in _FORECAST_DAYS]

    _set_window_title(
        fig, f"BBW8 – {config['title']} ({_name_prefix(config)}{config['sex']})"
    )

    total_days = last_day + 28
    tick_interval = max(7, (total_days // 10 // 7) * 7)  # ~10 ticks, snapped to weeks
    ax.xaxis.set_major_locator(mdates.DayLocator(interval=tick_interval))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.tick_params(axis="x", rotation=35)

    artists = []

    (raw_line,) = ax.plot(dates, values, "o", alpha=0.7, label="Raw data", markersize=7)
    artists.append(raw_line)

    if len(values) >= 3:
        (smooth_line,) = ax.plot(
            dates,
            smooth_values,
            "--",
            color="blue",
            alpha=0.5,
            linewidth=2,
            label="Savitzky-Golay smoothing",
        )
        artists.append(smooth_line)

    future_dates = [dates[0] + dt.timedelta(days=int(d)) for d in future_days]
    (lin_line,) = ax.plot(
        future_dates,
        future_values_linear,
        linestyle=":",
        color="green",
        alpha=0.6,
        label="Linear extrapolation",
    )
    artists.append(lin_line)

    (quad_line,) = ax.plot(
        future_dates,
        future_values_quad,
        linestyle="dotted",
        color="#17becf",
        linewidth=2,
        label="Cubic extrapolation",
    )
    artists.append(quad_line)

    for ys, color, marker, label in (
        (preds_quad, "#17becf", "*", "Forecasts (non-linear)"),
        (preds_lin, "teal", "^", "Forecasts (linear)"),
    ):
        scatter = ax.scatter(
            forecast_dates,
            ys,
            color=color,
            marker=marker,
            s=150,
            zorder=5,
            label=label,
            visible=False,
        )
        artists.append(scatter)

    who_mask = weeks * 7 <= last_day + 28
    weeks_plot = weeks[who_mask]
    all_percentiles_plot = {k: v[who_mask] for k, v in all_percentiles.items()}
    month_dates = [dates[0] + dt.timedelta(days=int(w * 7)) for w in weeks_plot]

    closest_percentiles = set(percentiles)
    if not explicit_percentiles and len(days) > 0:
        closest_percentiles = _find_closest_percentiles(
            percentiles, all_percentiles, days, weeks * 7, values
        )

    who_lines = []
    for p in sorted(percentiles):
        col_key = _PERCENTILE_MAP.get(p)
        if col_key and col_key in all_percentiles_plot:
            (who_line,) = ax.plot(
                month_dates,
                all_percentiles_plot[col_key],
                "-o",
                label=f"{p}th percentile",
                markersize=5,
                color=_PERCENTILE_COLORS.get(p, "gray"),
                visible=(explicit_percentiles or p in closest_percentiles),
            )
            who_lines.append(who_line)
            artists.append(who_line)

    ax.set_title(
        f"Linear vs. non-linear extrapolation with WHO percentiles – {config['title']} ({_name_prefix(config)}{config['sex']})"
    )
    ax.set_xlabel("Date")
    ax.set_ylabel(config["ylabel"])
    ax.grid(visible=True, linestyle=":")

    legend_cid = _setup_interactive_legend(fig, ax, artists)

    unit = config["unit"]
    cursor = _setup_hover(
        [raw_line, *who_lines],
        lambda x, y: f"{mdates.num2date(x).strftime('%d %b %Y')}\n{y:.1f} {unit}",
    )

    nav_cid = _setup_navigation(fig, metric_name, redraw_fn)

    fig.tight_layout()

    print(f"\n=== {config['title']} ===")
    print(f"Total data points: {len(values)}")
    print(f"Savgol window length: {window}")
    print(f"Last value on {dates[-1].strftime('%d %b %Y')}: {values[-1]:.1f} {unit}")
    print("\nForecasts:")
    forecast_labels = ("+1 week ", "+2 weeks", "+4 weeks")
    forecast_dates_str = [d.strftime("%d %b %Y") for d in forecast_dates]
    for prefix, preds in (("[Linear]", preds_lin), ("[Cubic] ", preds_quad)):
        for label, ds, val in zip(
            forecast_labels, forecast_dates_str, preds, strict=False
        ):
            print(f"{prefix} {label} ({ds}): {val:.1f} {unit}")

    if save_plot:
        out = f"plot_{metric_name}_{config['sex']}.png"
        fig.savefig(out, bbox_inches="tight", dpi=150)
        print(f"\nPlot saved: {out}")

    return nav_cid, legend_cid, cursor


def plot_weight_for_length(
    config,
    data,
    metric_name,
    save_plot,
    percentiles,
    explicit_percentiles,
    fig,
    ax,
    redraw_fn,
):
    """Render the weight-for-length metric into fig/ax."""
    lengths, all_percentiles = load_who_percentiles_by_length(
        config["csv_file"], scale=config["scale"]
    )

    data_lengths = np.array([length for length, _ in data])
    data_weights = np.array([w for _, w in data])

    has_regression = len(data) >= 2
    if has_regression:
        m, b = np.polyfit(data_lengths, data_weights, 1)
        f_linear = np.poly1d((m, b))
        length_range = np.linspace(min(data_lengths) - 2, max(data_lengths) + 5, 100)
        predicted_weights = f_linear(length_range)
    else:
        print(
            "Note: Not enough data points for linear regression in weight-for-length analysis"
        )

    _set_window_title(
        fig, f"BBW8 – {config['title']} ({_name_prefix(config)}{config['sex']})"
    )

    artists = []

    (raw_line,) = ax.plot(
        data_lengths,
        data_weights,
        "o",
        alpha=0.7,
        label="Measurements",
        markersize=10,
    )
    artists.append(raw_line)

    if has_regression:
        (reg_line,) = ax.plot(
            length_range,
            predicted_weights,
            "--",
            color="blue",
            alpha=0.7,
            linewidth=2,
            label="Linear regression",
        )
        artists.append(reg_line)

    closest_percentiles = set(percentiles)
    if not explicit_percentiles and len(data_lengths) > 0:
        closest_percentiles = _find_closest_percentiles(
            percentiles, all_percentiles, data_lengths, lengths, data_weights
        )

    who_lines = []
    for p in sorted(percentiles):
        col_key = _PERCENTILE_MAP.get(p)
        if col_key and col_key in all_percentiles:
            (who_line,) = ax.plot(
                lengths,
                all_percentiles[col_key],
                "-",
                label=f"{p}th percentile",
                linewidth=2,
                color=_PERCENTILE_COLORS.get(p, "gray"),
                visible=(explicit_percentiles or p in closest_percentiles),
            )
            who_lines.append(who_line)
            artists.append(who_line)

    ax.set_title(
        f"WHO percentiles – {config['title']} ({_name_prefix(config)}{config['sex']})"
    )
    ax.set_xlabel(config["xlabel"])
    ax.set_ylabel(config["ylabel"])
    ax.grid(visible=True, linestyle=":")

    legend_cid = _setup_interactive_legend(fig, ax, artists)

    unit = config["unit"]
    cursor = _setup_hover(
        [raw_line, *who_lines], lambda x, y: f"{x:.1f} cm\n{y:.1f} {unit}"
    )

    nav_cid = _setup_navigation(fig, metric_name, redraw_fn)

    fig.tight_layout()

    print(f"\n=== {config['title']} ===")
    print(f"Total data points: {len(data)}")
    print("Data points (length, weight):")
    for length, weight in zip(data_lengths, data_weights, strict=False):
        print(f"  {length:.1f} cm -> {weight:.0f} g")

    if save_plot:
        out = f"plot_weight-for-length_{config['sex']}.png"
        fig.savefig(out, bbox_inches="tight", dpi=150)
        print(f"\nPlot saved: {out}")

    return nav_cid, legend_cid, cursor


# }}}

# {{{ CLI — argument parsing and entry point


def main():
    parser = argparse.ArgumentParser(
        description="WHO percentile analysis (weight, length, head circumference) for boys or girls",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s weight                           # Show weight for age (boys)
  %(prog)s weight --sex girl                # Same metric, girl/girls/female reference data
  %(prog)s length --no-show --save-as-png   # Save length only, do not display
  %(prog)s head                             # Show head circumference (not saved by default)
  %(prog)s weight-for-length --save-as-png  # Show and save weight for length
  %(prog)s weight -p 3,50,97                # Show only the 3rd, 50th and 97th percentile
  %(prog)s weight -p 10,25,50,75,90         # Show multiple percentiles
  %(prog)s weight -c alice.toml             # Use a different config file
        """,
    )

    parser.add_argument(
        "metric",
        nargs="?",
        default="weight",
        choices=list(METRICS.keys()),
        help="Metric to plot (default: weight)",
    )
    parser.add_argument(
        "-s",
        "--sex",
        choices=list(SEX_DIR.keys()) + list(_SEX_ALIASES.keys()),
        default=None,
        help="WHO reference data set to use; overrides the sex field in the config file",
    )
    parser.add_argument(
        "--no-show", action="store_true", help="Do not display the plot (save only)"
    )
    parser.add_argument(
        "--save-as-png",
        action="store_true",
        dest="save_as_png",
        help="Save the plot as a PNG file",
    )
    parser.add_argument(
        "-p",
        "--percentiles",
        type=str,
        default=None,
        help='Comma-separated list of percentiles to display (e.g. "3,25,50,75"). '
        "Available: 2, 3, 5, 10, 25, 50, 75, 90, 95, 97, 98",
    )
    parser.add_argument(
        "-c",
        "--config",
        default="data.toml",
        metavar="FILE",
        help="TOML file with measurement data (default: data.toml)",
    )

    args = parser.parse_args()

    percentiles, explicit_percentiles = _parse_percentiles(args.percentiles)

    metric = args.metric
    show_plot = not args.no_show
    save_plot = args.save_as_png
    app_data = load_config(args.config)
    sex = _normalize_sex(args.sex or app_data.get("sex") or "boys")
    if sex not in SEX_DIR:
        print(
            f"Error: Invalid sex '{sex}' in config (use boy/boys/male or girl/girls/female)"
        )
        sys.exit(1)

    if not show_plot:
        # Agg backend — just render and save, no window needed
        fig, ax = plt.subplots(figsize=(16, 9))
        plot_metric(
            metric,
            sex=sex,
            save_plot=save_plot,
            percentiles=percentiles,
            explicit_percentiles=explicit_percentiles,
            app_data=app_data,
            fig=fig,
            ax=ax,
            redraw_fn=None,
        )
        plt.close(fig)
        return

    fig = plt.figure(figsize=(16, 9))
    _active = []  # holds (nav_cid, legend_cid, cursor) for the current render

    def redraw(new_metric):
        nonlocal metric
        metric = new_metric
        # Disconnect old event handlers and remove old cursor
        if _active:
            nav_cid, legend_cid, cursor = _active.pop()
            for cid in (nav_cid, legend_cid):
                if cid is not None:
                    fig.canvas.mpl_disconnect(cid)
            cursor.remove()
        fig.clf()
        new_ax = fig.add_subplot(111)
        result = plot_metric(
            metric,
            sex=sex,
            save_plot=save_plot,
            percentiles=percentiles,
            explicit_percentiles=explicit_percentiles,
            app_data=app_data,
            fig=fig,
            ax=new_ax,
            redraw_fn=redraw,
        )
        _active.append(result)
        fig.canvas.draw_idle()

    ax = fig.add_subplot(111)
    result = plot_metric(
        metric,
        sex=sex,
        save_plot=save_plot,
        percentiles=percentiles,
        explicit_percentiles=explicit_percentiles,
        app_data=app_data,
        fig=fig,
        ax=ax,
        redraw_fn=redraw,
    )
    _active.append(result)
    plt.show()


if __name__ == "__main__":
    main()

# }}}

# vim: foldmethod=marker
