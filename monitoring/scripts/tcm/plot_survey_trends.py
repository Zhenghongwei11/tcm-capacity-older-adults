"""Generate editable, single-sheet figures from the monitoring aggregates."""
import csv
from pathlib import Path

import xlsxwriter


BLUE, RUST, TEAL = "#005E8C", "#A43C00", "#007267"
INK, GRID = "#153950", "#DAE3E9"


def read_rows(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def setup(book, name, widths, title, columns):
    sheet = book.add_worksheet(name)
    sheet.hide_gridlines(2)
    sheet.fit_to_pages(1, 1)
    sheet.set_paper(1)
    sheet.set_margins(.35, .35, .4, .4)
    sheet.center_horizontally()
    for i, width in enumerate(widths):
        sheet.set_column_pixels(i, i, width)
    common = dict(font_name="Arial", font_size=10, valign="vcenter", text_wrap=True)
    heading = book.add_format(dict(common, bg_color=INK, font_color="white", bold=True, font_size=12))
    header = book.add_format(dict(common, font_color=INK, bg_color="#E4EDF2", bold=True, align="center"))
    sheet.merge_range(0, 0, 0, columns-1, title, heading)
    sheet.set_row(0, 38)
    sheet.set_row(1, 6)
    return sheet, header


def finish(book, sheet, chart, pos, alt, last_col, bottom, notes):
    sheet.insert_chart(pos, chart, {"description": alt})
    fmt = book.add_format(dict(font_name="Arial", font_size=10, font_color=INK,
                               valign="vcenter", text_wrap=True))
    for label, text, height in notes:
        sheet.merge_range(bottom, 0, bottom, last_col, label + "  " + text, fmt)
        sheet.set_row(bottom, height)
        bottom += 1
    sheet.print_area(0, 0, bottom-1, last_col)


def trends(path, rows, title, alt, notes=()):
    if [int(r["year"]) for r in rows] != [2011, 2013, 2015, 2018]:
        raise ValueError("Expected the four survey waves in chronological order")
    with xlsxwriter.Workbook(path) as book:
        sheet, header = setup(book, "Trends", [118, 236, 306], title, 3)
        sheet.write_row(2, 0, ["Year", "People reporting any use", "Mean share of conditions treated"], header)
        sheet.set_row(2, 23)
        year = book.add_format(dict(font_name="Arial", font_size=10, align="center", bold=True, font_color=INK))
        pct = book.add_format(dict(font_name="Arial", font_size=10, num_format="0.0%", align="center"))
        for row, item in enumerate(rows, 3):
            sheet.set_row(row, 17)
            sheet.write_number(row, 0, int(item["year"]), year)
            for col, key in enumerate(("any", "share"), 1):
                sheet.write_number(row, col, float(item[key]), pct)
        chart = book.add_chart({"type": "scatter", "subtype": "straight_with_markers"})
        for col, color, marker in [(1, BLUE, "circle"), (2, RUST, "square")]:
            chart.add_series({
                "name": ["Trends", 2, col], "categories": ["Trends", 3, 0, 6, 0],
                "values": ["Trends", 3, col, 6, col],
                "line": {"color": color, "width": 2, "dash_type": "solid" if col == 1 else "dash"},
                "marker": {"type": marker, "size": 7, "fill": {"color": color}, "border": {"color": color}},
            })
        chart.set_x_axis({"min": 2011, "max": 2018, "major_unit": 1, "num_format": "0",
                          "major_gridlines": {"visible": False}})
        chart.set_y_axis({"min": 0, "max": .35, "major_unit": .05, "num_format": "0%",
                          "major_gridlines": {"visible": True, "line": {"color": GRID}}})
        chart.set_legend({"position": "bottom", "font": {"size": 10}})
        chart.set_size({"width": 656, "height": 344})
        finish(book, sheet, chart, "A9", alt, 2, 26, notes)


def paired_plot(path, rows, title, alt, notes=()):
    # Reductions and their CIs come from paired draws, not differences of CI endpoints.
    data = {(r["group"], r["measure"]): r for r in rows}
    groups = ("all", "two_plus")
    if len(data) != len(rows):
        raise ValueError("Duplicate group and measure")
    for group in groups:
        full, common, change = (data[group, key] for key in ("full_gap", "common_gap", "change"))
        if len({r["n"] for r in (full, common, change)}) != 1:
            raise ValueError("Expected the same participants in both comparisons")
        if abs(float(full["pp"]) - float(common["pp"]) - float(change["pp"])) > 1e-8:
            raise ValueError("Inconsistent paired difference")
    series = [
        ("full_gap", "All conditions", BLUE, "circle"),
        ("common_gap", "Same conditions", RUST, "square"),
        ("change", "Reduction", TEAL, "diamond"),
    ]
    with xlsxwriter.Workbook(path) as book:
        sheet, header = setup(book, "Paired", [165, 165, 103, 116, 116, 84, 84, 72], title, 5)
        sheet.write_row(19, 0, ["Common conditions", "Comparison", "Estimate", "95% CI low",
                               "95% CI high", "Left error", "Right error", "Plot row"], header)
        sheet.set_row(19, 24)
        chart = book.add_chart({"type": "scatter"})
        for j, (key, label, color, symbol) in enumerate(series):
            start = 20 + j * 2
            style = dict(font_name="Arial", font_size=10, font_color=INK, valign="vcenter",
                         bg_color="#F1F6F8" if j % 2 else "white")
            group_fmt = book.add_format(style)
            label_fmt = book.add_format(dict(style, font_color=color, bold=True))
            number = book.add_format(dict(style, num_format="0.00", align="center"))
            guide = book.add_format(dict(style, align="center", font_color="#536977", font_size=9))
            error = book.add_format(dict(style, align="center", font_color="#536977",
                                         font_size=9, num_format="0.00"))
            left, right = [], []
            for g, group in enumerate(groups):
                r = data[group, key]
                row = start + g
                i = row + 1
                value, lo, hi = (float(r[k]) for k in ("pp", "low", "high"))
                if not -3 <= lo <= value <= hi <= 8:
                    raise ValueError("Check limits before plotting this interval")
                left.append(value - lo)
                right.append(hi - value)
                sheet.set_row(row, 17)
                sheet.write(row, 0, f"{g+1}+ (n = {int(r['n']):,})", group_fmt)
                sheet.write(row, 1, label, label_fmt)
                sheet.write_row(row, 2, [value, lo, hi], number)
                sheet.write_formula(row, 5, f"=C{i}-D{i}", error, left[-1])
                sheet.write_formula(row, 6, f"=E{i}-C{i}", error, right[-1])
                sheet.write_number(row, 7, 7 - j - 4*g, guide)
            chart.add_series({
                "name": ["Paired", start, 1], "categories": ["Paired", start, 2, start+1, 2],
                "values": ["Paired", start, 7, start+1, 7], "line": {"none": True},
                "marker": {"type": symbol, "size": 8, "fill": {"color": color}, "border": {"color": color}},
                "x_error_bars": {"type": "custom", "line": {"width": 1.5, "color": color},
                                 "minus_values": f"=Paired!$F${start+1}:$F${start+2}",
                                 "plus_values": f"=Paired!$G${start+1}:$G${start+2}",
                                 "minus_data": left, "plus_data": right},
            })
        chart.set_x_axis({"min": -3, "max": 8, "major_unit": 1, "name": "Percentage points",
                          "name_font": {"size": 10}, "label_position": "low",
                          "major_gridlines": {"visible": True, "line": {"color": GRID}},
                          "major_tick_mark": "none", "line": {"none": True}})
        chart.set_y_axis({"min": 0, "max": 8, "major_unit": 1, "major_tick_mark": "none",
                          "num_format": '[=6]"≥1 condition";[=2]"≥2 conditions";""',
                          "label_position": "low", "num_font": {"size": 10, "bold": True},
                          "major_gridlines": {"visible": False}, "line": {"color": "#647986"}})
        chart.set_legend({"position": "bottom", "font": {"size": 10}})
        chart.set_size({"width": 658, "height": 316})
        finish(book, sheet, chart, "A3", alt, 4, 26, notes)


if __name__ == "__main__":
    root = Path("results/monitoring")
    out = Path("plots/monitoring")
    out.mkdir(exist_ok=True, parents=True)
    trends(out/"survey_trends.xlsx", read_rows(root/"monitoring.tsv"),
           "Chinese medicine use among older adults in China, 2011–18",
           "Line chart comparing any use and the mean share of conditions treated across four survey waves.")
    paired_plot(out/"paired_gaps.xlsx", read_rows(root/"comparison/paired_checks.tsv"),
                "Gap between changes in any use and mean share treated, China, 2011–18",
                "Dot plot showing gaps and reductions with 95% confidence intervals for two overlapping groups.",
                [("Notes", "“All conditions” includes all valid responses each year. “Same conditions” includes illnesses with valid responses in both years for that person. Reduction is the first gap minus the second. Horizontal bars show 95% confidence intervals. The group with at least two common conditions is a subset of the first group.", 72)])
