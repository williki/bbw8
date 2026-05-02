# BBW8

**BBW8** is short for *baby weight* — **bb** for baby, **w** for weight, and **8** as a homophone for "-eight".
It plots infant growth measurements against WHO reference percentiles for boys or girls,
with Savitzky-Golay smoothing and linear / cubic extrapolation to project upcoming measurements.
All four WHO growth metrics are supported: weight, length, head circumference, and weight-for-length.

## Screenshots

| Weight for age | Length for age |
|:-:|:-:|
| ![Weight for age](screenshots/screenshot-weight.png) | ![Length for age](screenshots/screenshot-length.png) |

| Head circumference for age | Weight for length |
|:-:|:-:|
| ![Head circumference for age](screenshots/screenshot-head.png) | ![Weight for length](screenshots/screenshot-weight-for-length.png) |

## Features

- **Multiple metrics**: weight, length, head circumference, weight-for-length
- **WHO percentiles**: loaded from the bundled CSV files
- **Smoothing**: Savitzky-Golay filter
- **Extrapolation**: linear and cubic models
- **Forecasts**: 1, 2 and 4 weeks ahead
- **Interactive legend**: click an entry to toggle visibility
- **Hover tooltips**: read the exact value of any data point
- **Keyboard navigation**: ← / → (or Tab) cycles through metrics

## Installation

This project uses [uv](https://github.com/astral-ai/uv) and requires
Python ≥ 3.11.

```sh
uv sync
```

On Linux with GTK, install the optional GTK backend for a native window:

```sh
uv sync --extra gtk
```

On macOS/Windows the Agg backend is used automatically (no GUI window;
use `--save-as-png` to save the plot).


## Usage

### Weight (default)

```sh
uv run main.py
# or
uv run main.py weight
```

### Length

```sh
uv run main.py length
```

### Head circumference

```sh
uv run main.py head
```

### Weight-for-length

```sh
uv run main.py weight-for-length
```

### Boys vs. girls

The default reference data set is **boys**. Pass `--sex girls` (or `-s girls`)
to compare against the WHO girls percentiles instead.

```sh
uv run main.py weight --sex girls
uv run main.py length -s girls --save-as-png
```

Exported PNGs are suffixed with the sex (`plot_weight_boys.png`,
`plot_weight_girls.png`, etc.) so both can coexist.

### Save the plot to a PNG

`--save-as-png` writes `plot_<metric>_<sex>.png`. `--no-show` skips the GUI window
(useful for headless / scripted runs).

```sh
uv run main.py weight --save-as-png
uv run main.py length --save-as-png --no-show
uv run main.py head --save-as-png
```

### Choose specific percentiles

By default the two percentiles closest to the data are highlighted; the rest
are loaded but hidden (toggle them in the legend). Pass `-p` to display an
explicit set instead.

```sh
uv run main.py weight -p 3,50,97
uv run main.py weight -p 10,25,50,75,90
```

Available percentiles: 2, 3, 5, 10, 25, 50, 75, 90, 95, 97, 98.

### Use a different config file

Pass `-c` to load measurements from any TOML file. This lets you keep one
file per child:

```sh
uv run main.py weight -c alice.toml
uv run main.py weight -c bob.toml
```

### Show help

```sh
uv run main.py --help
```

## Measurement data

Measurements are stored in a TOML file (default: `data.toml`). The shipped
file contains placeholder values — replace them with your own.

```toml
name = "Alice"
sex  = "girls"

weight = [
    {date = "01 Jan 2025", value = 3500},
    {date = "08 Jan 2025", value = 3750},
]

length = [
    {date = "01 Jan 2025", value = 50.0},
]

circumference = [
    {date = "01 Jan 2025", value = 35.0},
]
```

`name` and `sex` appear in plot titles. `sex` can be overridden on the command
line with `-s`. Dates must use `"DD Mon YYYY"` with English month abbreviations.
Weights are in grams; lengths and circumferences in centimetres.

For weight-for-length, `weight` and `length` entries that share the same date
are automatically paired.

## WHO reference data

The WHO percentile data lives in the bundled CSV files (one set per sex):

- `WHO-Boys-Weight-for-age-Percentiles.csv` / `WHO-Girls-Weight-for-age-Percentiles.csv`
- `WHO-Boys-Length-for-age-Percentiles.csv` / `WHO-Girls-Length-for-age-Percentiles.csv`
- `WHO-Boys-Head-Circumference-for-age-Percentiles.csv` / `WHO-Girls-Head-Circumference-for-age-Percentiles.csv`
- `WHO-Boys-Weight-for-length-Percentiles.csv` / `WHO-Girls-Weight-for-length-Percentiles.csv`

Source: [WHO Child Growth Standards (0–5 years)](https://www.who.int/tools/child-growth-standards/standards).

The WHO Child Growth Standards are copyright © World Health Organization and are
reproduced here for non-commercial use in accordance with WHO's terms of use.
The MIT licence in this repository covers the code only, not the WHO data files.

## Output

With `--save-as-png`, a PNG is written (`plot_weight_<sex>.png`,
`plot_length_<sex>.png`, `plot_head_<sex>.png`,
`plot_weight-for-length_<sex>.png`). Each plot contains:

- Raw data points
- Savitzky-Golay smoothing
- Linear and cubic extrapolation
- WHO percentiles (selectable via the legend)
- Forecasts at +1, +2 and +4 weeks

Press **Q** (or close the window) to exit. Use **←** / **→** to cycle
between metrics.

## License

[MIT](LICENSE)
