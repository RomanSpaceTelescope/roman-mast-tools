#!/usr/bin/env python3
"""
Script to extract CAR (Commissioning Activity Record) information from the RST
commissioning CAST As-Run spreadsheet.

Extracts: CAR number, CAR name, APT program, UTC start time (ISO 8601), and duration.

Start time = first step of the CAR that has a real as-run time (column D),
combined with the DOY from column E. If no step has an as-run time
(e.g., all 'Skip' / 'Delayed' / 'Executed in OAR'), the planned DOY/time from
column E is used instead and flagged in the Start_Source column.

Ignores CARs that are crossed out (strikethrough formatting) or contain "analysis".
Ignores interleaved OAR rows, AOS/LOS rows, and other non-step rows.
"""

import re
import sys
from pathlib import Path
from datetime import datetime, timedelta, time as dtime

import openpyxl
import pandas as pd

import roman_cmdlog

# ---------------------------------------------------------------------------
# Column layout (0-based). Adjust here if the spreadsheet layout changes again.
#   A: CAR ID / Name      B: Step         C: MET
#   D: As Run Start (UTC) E: DOY\nTime    F: Duration
#   G: Owner              H: Step Description
# ---------------------------------------------------------------------------
COL = {
    'car': 0,
    'step': 1,
    'met': 2,
    'as_run': 3,
    'doy_time': 4,
    'duration': 5,
    'owner': 6,
    'description': 7,
}

TIME_RE = re.compile(r'(?<![\d:])(\d{1,2}):(\d{2})(?::(\d{2}))?(?![\d:])')
DURATION_RE = re.compile(r'(\d{1,3}):(\d{2}):(\d{2})')
STEP_RE = re.compile(r'^\d{3}(?:\.\d+)*\.\d{3,4}[a-z]?$', re.IGNORECASE)
CAR_HEADER_RE = re.compile(r'^(CAR-[\d.]+)\s*[:\-]?\s*(.*)$', re.IGNORECASE)


# ---------------------------------------------------------------------------
# Formatting / parsing helpers
# ---------------------------------------------------------------------------
def is_strikethrough(cell):
    """Check if a cell has strikethrough formatting."""
    return bool(cell is not None and cell.font and cell.font.strike)


def cell_value(cells, key):
    """Safely get a cell value by logical column name."""
    idx = COL[key]
    return cells[idx].value if idx < len(cells) else None


def extract_apt_from_name(name):
    """Extract APT program number from CAR name if present."""
    match = re.search(r'\(APT\s+(\d+)\)', name)
    if match:
        return match.group(1)
    match = re.search(r'APT\s+(\d+)', name)
    if match:
        return match.group(1)
    return None


def extract_apt_from_description(description):
    """Extract APT program number from step description (e.g., 'PID 1054')."""
    if description is None:
        return None
    match = re.search(r'PID\s+(\d+)', str(description))
    return match.group(1) if match else None


def parse_time(value):
    """
    Parse a time-of-day from a cell value. Returns (h, m, s) or None.

    Handles datetime/time objects, Excel day fractions, and free text such as
    '17:56', 'Began at 18:46', '23:48\\n\\nSUCCESS...'. Returns None for
    'Skip', 'Delayed', 'Executed in OAR', etc.
    """
    if value is None:
        return None
    if isinstance(value, datetime):
        return value.hour, value.minute, value.second
    if isinstance(value, dtime):
        return value.hour, value.minute, value.second
    if isinstance(value, timedelta):
        total = int(value.total_seconds()) % 86400
        return total // 3600, (total % 3600) // 60, total % 60
    if isinstance(value, (int, float)):
        if 0 <= value < 1:  # Excel fraction of a day
            total = round(value * 86400) % 86400
            return total // 3600, (total % 3600) // 60, total % 60
        return None

    match = TIME_RE.search(str(value))
    if not match:
        return None
    h, m, s = int(match.group(1)), int(match.group(2)), int(match.group(3) or 0)
    if h > 23 or m > 59 or s > 59:
        return None
    return h, m, s


def parse_doy_time(value):
    """
    Parse the 'DOY\\nTime' cell (column E). Returns (doy, (h, m, s) or None).
    """
    if value is None:
        return None, None
    if isinstance(value, (int, float)):
        doy = int(value)
        return (doy if 1 <= doy <= 366 else None), None

    parts = str(value).strip().split('\n')
    doy = None
    match = re.match(r'^\s*(\d{1,3})\s*$', parts[0])
    if match and 1 <= int(match.group(1)) <= 366:
        doy = int(match.group(1))
    planned = parse_time('\n'.join(parts[1:])) if len(parts) > 1 else None
    return doy, planned


def format_duration(value):
    """Normalize a duration cell to HH:MM:SS. Returns '' if not parseable."""
    if value is None:
        return ''
    if isinstance(value, timedelta):
        total = int(value.total_seconds())
    elif isinstance(value, (datetime, dtime)):
        return f"{value.hour:02d}:{value.minute:02d}:{value.second:02d}"
    elif isinstance(value, (int, float)):
        total = round(value * 86400)
    else:
        match = DURATION_RE.search(str(value))
        if not match:
            return ''
        return f"{int(match.group(1)):02d}:{match.group(2)}:{match.group(3)}"
    h, rem = divmod(total, 3600)
    m, s = divmod(rem, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


def build_utc(doy, hms, year, planned_hms=None):
    """
    Combine DOY + time into a datetime. If a planned time is given and the
    as-run time differs from it by more than 12 h, assume a midnight rollover
    and shift the date by +/-1 day.
    """
    base = datetime(year, 1, 1) + timedelta(days=int(doy) - 1)
    dt = base.replace(hour=hms[0], minute=hms[1], second=hms[2])
    if planned_hms:
        planned = base.replace(hour=planned_hms[0], minute=planned_hms[1],
                               second=planned_hms[2])
        diff = (dt - planned).total_seconds()
        if diff < -12 * 3600:
            dt += timedelta(days=1)
        elif diff > 12 * 3600:
            dt -= timedelta(days=1)
    return dt


def doy_to_iso(doy, time_str, year=2026):
    """Backward-compatible helper: DOY + 'HH:MM[:SS]' -> ISO 8601 string."""
    hms = parse_time(time_str)
    if doy is None or hms is None:
        return None
    return build_utc(doy, hms, year).strftime('%Y-%m-%dT%H:%M:%S')


def parse_car_header(text):
    """
    Parse a CAR header cell like:
        'CAR-095\\nACM Focus Sweep for Fine Guiding\\n (APT 1031)\\n\\nDuration:\\n02:58:00'
    Returns (car_number, car_name, apt, duration).
    """
    lines = [ln.strip() for ln in text.split('\n')]
    lines = [ln for ln in lines if ln]

    match = CAR_HEADER_RE.match(lines[0])
    car_number = match.group(1).upper() if match else lines[0]
    inline_name = match.group(2).strip() if match else ''

    name_parts = [inline_name] if inline_name else []
    for ln in lines[1:]:
        if ln.lower().startswith('duration'):
            break
        if re.fullmatch(r'\(?APT\s+\d+\)?', ln, re.IGNORECASE):
            continue
        name_parts.append(ln)
    car_name = re.sub(r'\s*\(APT\s+\d+\)', '', ' '.join(name_parts)).strip()

    apt = extract_apt_from_name(text)

    duration = ''
    dur_match = re.search(r'Duration:\s*(\d{1,3}:\d{2}:\d{2})', text, re.IGNORECASE)
    if dur_match:
        duration = format_duration(dur_match.group(1))

    return car_number, car_name, apt, duration


def step_belongs_to_car(step_value, car_prefix):
    """True if the step ID (column B) is a step of the current CAR."""
    if step_value is None:
        return False
    if isinstance(step_value, (int, float)):
        return True  # numeric step IDs lose their formatting; accept them
    step = str(step_value).strip()
    return bool(STEP_RE.match(step)) and step.startswith(car_prefix + '.')


# ---------------------------------------------------------------------------
# Main parser
# ---------------------------------------------------------------------------
def parse_spreadsheet(filepath, year=2026, sheet=None):
    """Parse the RST commissioning spreadsheet and extract CAR information."""
    wb = openpyxl.load_workbook(filepath, data_only=True)
    ws = wb[sheet] if sheet else wb.active

    cars = []
    current = None

    def finalize(car):
        if car is None:
            return
        if not car['Start_Time_UTC'] and car['_planned_start']:
            car['Start_Time_UTC'] = car['_planned_start']
            car['Start_Source'] = 'planned'
        cars.append({k: v for k, v in car.items() if not k.startswith('_')})

    for row in ws.iter_rows(min_row=1):
        excel_row = row[0].row
        a_val = cell_value(row, 'car')
        a_str = str(a_val).strip() if a_val is not None else ''

        # ---- New CAR header --------------------------------------------
        if a_str.upper().startswith('CAR-'):
            finalize(current)
            current = None
            first_line = a_str.split('\n')[0]

            if is_strikethrough(row[COL['car']]):
                print(f"Skipping crossed-out CAR at row {excel_row}: {first_line}")
                continue
            if 'analysis' in a_str.lower():
                print(f"Skipping analysis CAR at row {excel_row}: {first_line}")
                continue

            car_number, car_name, apt, duration = parse_car_header(a_str)
            current = {
                'CAR_Number': car_number,
                'CAR_Name': car_name,
                'APT_Program': apt,
                'Start_Time_UTC': None,
                'Duration': duration,
                'Start_Source': '',
                '_prefix': car_number[4:],   # 'CAR-190.36' -> '190.36'
                '_planned_start': None,
                '_last_doy': None,
                '_row': excel_row,
            }
            # Fall through: the header row usually also holds step .0000

        # ---- Non-CAR items in column A (OAR inserts, notes) -------------
        elif a_str:
            continue

        if current is None:
            continue

        # ---- Step row ---------------------------------------------------
        step_val = cell_value(row, 'step')
        if not step_belongs_to_car(step_val, current['_prefix']):
            continue  # AOS/LOS rows, blank rows, etc.

        doy, planned_hms = parse_doy_time(cell_value(row, 'doy_time'))
        if doy is None:
            doy = current['_last_doy']
        else:
            current['_last_doy'] = doy

        if doy is not None and not current['Start_Time_UTC']:
            as_run_hms = parse_time(cell_value(row, 'as_run'))
            if as_run_hms:
                dt = build_utc(doy, as_run_hms, year, planned_hms)
                current['Start_Time_UTC'] = dt.strftime('%Y-%m-%dT%H:%M:%S')
                current['Start_Source'] = 'as-run'
            elif planned_hms and not current['_planned_start']:
                dt = build_utc(doy, planned_hms, year)
                current['_planned_start'] = dt.strftime('%Y-%m-%dT%H:%M:%S')

        # Duration fallback: first step duration if not given in header
        if not current['Duration']:
            current['Duration'] = format_duration(cell_value(row, 'duration'))

        # APT fallback: from step description ("PID 1054")
        if not current['APT_Program']:
            apt = extract_apt_from_description(cell_value(row, 'description'))
            if apt:
                current['APT_Program'] = apt

    finalize(current)
    _approximate_missing_starts(cars)
    return cars


def _approximate_missing_starts(cars):
    """Give undated CARs the start of the nearest dated CAR earlier in CAST order
    (or the first dated CAR, for leading rows)."""
    dated = [i for i, c in enumerate(cars) if c['Start_Time_UTC']]
    if not dated:
        return
    for i, car in enumerate(cars):
        if car['Start_Time_UTC']:
            continue
        earlier = [j for j in dated if j < i]
        ref = cars[earlier[-1]] if earlier else cars[dated[0]]
        car['Start_Time_UTC'] = ref['Start_Time_UTC']
        car['Start_Source'] = 'approx'


def format_output_table(cars):
    """Format the CAR data as a clean table."""
    column_order = ['CAR_Number', 'CAR_Name', 'APT_Program',
                    'Start_Time_UTC', 'Duration', 'Start_Source']
    df = pd.DataFrame(cars, columns=column_order)
    return df.fillna('')

# ---------------------------------------------------------------------------
# Temperature / heater set-point changes
# ---------------------------------------------------------------------------
TEMP_COMMANDS = ['wfi_mce_htr_setpoint', 'wfi_fpe_mcu_htr_ctrl']
TEMP_CMD_COL = 8    # column I – command / proc reference
TEMP_DESC_COL = 7   # column H – step description
_HALF_DAY = 12 * 3600
_HMS_RE = re.compile(r'(?<![\d:])(\d{1,2}):(\d{2})(?::(\d{2}))?(?![\d:])')
_NOT_RUN_RE = re.compile(r'\b(skip|skipped|not executed|not needed|delayed|replaced)\b', re.I)

TEMP_COLUMNS = ['Time_UTC', 'Time_Source', 'Status', 'ID', 'Preceding_CAR',
                'Command', 'Arguments', 'Description', 'As_Run_Raw', 'Excel_Row']


def _temp_cmd_regex(names):
    alt = '|'.join(re.escape(n) for n in names)
    return re.compile(rf'\b({alt})\s*\(([^)]*)\)', re.IGNORECASE)


def _seconds_of_day(value):
    """Seconds since midnight from a time-like cell value, or None."""
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (datetime, dtime)):
        return value.hour * 3600 + value.minute * 60 + value.second
    if isinstance(value, timedelta):
        return int(value.total_seconds()) % 86400
    if isinstance(value, (int, float)):
        return int(round(value * 86400)) if 0 <= value < 1 else None
    m = _HMS_RE.search(str(value))
    if not m:
        return None
    h, mi, s = int(m.group(1)), int(m.group(2)), int(m.group(3) or 0)
    if h > 23 or mi > 59 or s > 59:
        return None
    return h * 3600 + mi * 60 + s


def _split_doy_time(value):
    """Column E ('265\\n21:32:00') -> (doy, seconds_of_day); either may be None."""
    if value is None or isinstance(value, bool):
        return None, None
    if isinstance(value, (int, float)):
        v = int(value)
        return (v if 1 <= v <= 366 else None), None
    m = re.match(r'^\s*(\d{1,3})\s+(.*)$', str(value), re.S)
    if m and 1 <= int(m.group(1)) <= 366:
        return int(m.group(1)), _seconds_of_day(m.group(2))
    s = str(value).strip()
    if s.isdigit() and 1 <= int(s) <= 366:
        return int(s), None
    return None, _seconds_of_day(s)


def _rollover(doy, t_sec, anchor_sec):
    """Shift DOY by ±1 if t_sec and anchor_sec are > 12 h apart (midnight crossing)."""
    if anchor_sec is None:
        return doy
    if t_sec - anchor_sec > _HALF_DAY:
        return doy - 1
    if anchor_sec - t_sec > _HALF_DAY:
        return doy + 1
    return doy


def parse_temperature_changes(filepath, year=2026, sheet=None, commands=None):
    """Find every row whose column I contains a heater set-point command."""
    rx = _temp_cmd_regex(commands or TEMP_COMMANDS)
    wb = openpyxl.load_workbook(filepath, data_only=True)
    ws = wb[sheet] if sheet else wb.active

    events = []
    preceding_car = None
    ref = None  # (doy, sec) of most recent resolved time, for OAR rows w/o DOY

    for row in ws.iter_rows():
        def val(i):
            return row[i].value if i < len(row) else None

        a = val(0)
        a_first = str(a).strip().split('\n')[0].strip() if a is not None else ''
        if a_first.upper().startswith('CAR-'):
            preceding_car = a_first

        # ---- resolve this row's time (always, so `ref` stays current) ----
        doy_e, planned_sec = _split_doy_time(val(4))
        as_run_raw = val(3)
        as_run_sec = _seconds_of_day(as_run_raw)

        if as_run_sec is not None:
            t_sec, source = as_run_sec, 'as-run'
        else:
            t_sec, source = planned_sec, 'planned'

        abs_doy = None
        if t_sec is not None:
            if doy_e is not None:
                abs_doy = _rollover(doy_e, t_sec, planned_sec)
            elif ref is not None:
                abs_doy = _rollover(ref[0], t_sec, ref[1])
            if abs_doy is not None:
                ref = (abs_doy, t_sec)

        # ---- look for heater commands in column I ----
        cmd = val(TEMP_CMD_COL)
        if cmd is None:
            continue
        hits = rx.findall(str(cmd))
        if not hits:
            continue

        if is_strikethrough(row[0]) or (TEMP_CMD_COL < len(row)
                                        and is_strikethrough(row[TEMP_CMD_COL])):
            print(f"Skipping crossed-out heater command at row {row[0].row}: {a_first}")
            continue

        step = val(1)
        if a_first and not a_first.upper().startswith('CAR-'):
            src_id = a_first                      # e.g. OAR-1748
        else:
            src_id = str(step).strip() if step is not None else a_first

        if as_run_sec is not None:
            status = 'executed'
        elif as_run_raw is not None and _NOT_RUN_RE.search(str(as_run_raw)):
            status = 'not run'
        else:
            status = 'unknown'

        when = None
        if abs_doy is not None and t_sec is not None:
            when = (datetime(year, 1, 1) + timedelta(days=abs_doy - 1, seconds=t_sec)
                    ).strftime('%Y-%m-%dT%H:%M:%S')

        desc = val(TEMP_DESC_COL)
        desc1 = str(desc).strip().split('\n')[0][:100] if desc else ''
        raw = None if as_run_sec is not None and _HMS_RE.fullmatch(str(as_run_raw).strip() or '') \
            else (str(as_run_raw).strip() if as_run_raw is not None else None)

        for name, args in hits:
            events.append({
                'Time_UTC': when,
                'Time_Source': source if when else None,
                'Status': status,
                'ID': src_id,
                'Preceding_CAR': preceding_car,
                'Command': name.lower(),
                'Arguments': ' '.join(args.split()),
                'Description': desc1,
                'As_Run_Raw': raw,
                'Excel_Row': row[0].row,
            })

    return events


def format_temp_table(events):
    return pd.DataFrame(events, columns=TEMP_COLUMNS)


def build_timeline(car_df, temp_df):
    """Merge CAR starts and heater commands into one chronological table."""
    rows = []
    for _, r in car_df.iterrows():
        apt = r.get('APT_Program')
        rows.append({'Time_UTC': r.get('Start_Time_UTC'), 'Type': 'CAR',
                     'ID': r.get('CAR_Number'), 'Name': r.get('CAR_Name'),
                     'Detail': f"APT {apt}" if pd.notna(apt) and apt else '',
                     'Duration': r.get('Duration')})
    for _, r in temp_df.iterrows():
        rows.append({'Time_UTC': r['Time_UTC'], 'Type': 'TEMP',
                     'ID': r['ID'], 'Name': r['Description'],
                     'Detail': f"{r['Command']}({r['Arguments']}) [{r['Status']}]",
                     'Duration': None})
    tl = pd.DataFrame(rows, columns=['Time_UTC', 'Type', 'ID', 'Name', 'Detail', 'Duration'])
    return tl.sort_values('Time_UTC', na_position='last', kind='stable')

@roman_cmdlog.logged('extract_car_info.py')
def main():
    usage = ("Usage: python extract_car_info.py <spreadsheet_file> [output_csv] "
             "[--year YYYY] [--sheet NAME] [--temp-cmd NAME ...] [--no-temps]")
    args = sys.argv[1:]
    if not args:
        print(usage)
        sys.exit(1)

    input_file, output_file = args[0], None
    year, sheet = 2026, None
    temp_cmds, do_temps = list(TEMP_COMMANDS), True

    i = 1
    while i < len(args):
        a = args[i]
        if a == '--year' and i + 1 < len(args):
            year = int(args[i + 1]); i += 2
        elif a == '--sheet' and i + 1 < len(args):
            sheet = args[i + 1]; i += 2
        elif a == '--temp-cmd' and i + 1 < len(args):
            temp_cmds.append(args[i + 1]); i += 2
        elif a == '--no-temps':
            do_temps = False; i += 1
        else:
            output_file = a; i += 1

    if not Path(input_file).exists():
        print(f"Error: File '{input_file}' not found.")
        sys.exit(1)

    stem = Path(input_file).stem
    print(f"Processing: {input_file}\nUsing year: {year}\n")

    # ---- CARs ----
    cars = parse_spreadsheet(input_file, year, sheet=sheet)
    df = format_output_table(cars)
    print(f"\nFound {len(df)} CAR entries (excluding crossed-out and analysis items):\n")
    print(df.to_string(index=False))
    if 'Start_Source' in df.columns:
        n_planned = int((df['Start_Source'] == 'planned').sum())
        if n_planned:
            print(f"\n{n_planned} CAR(s) used planned (not as-run) start times.")

    if output_file:
        df.to_csv(output_file, index=False)
        print(f"\nSaved to: {output_file}")
    df.to_csv(f"{stem}_CAR_Summary.csv", index=False)
    print(f"Saved to: {stem}_CAR_Summary.csv")

    # ---- Heater set-point changes ----
    if do_temps:
        events = parse_temperature_changes(input_file, year, sheet=sheet, commands=temp_cmds)
        tdf = format_temp_table(events)
        print(f"\nFound {len(tdf)} heater set-point command(s) "
              f"matching: {', '.join(temp_cmds)}\n")
        if len(tdf):
            print(tdf.drop(columns=['Excel_Row']).to_string(index=False))
        tdf.to_csv(f"{stem}_Temp_Changes.csv", index=False)
        print(f"Saved to: {stem}_Temp_Changes.csv")

        tl = build_timeline(df, tdf)
        tl.to_csv(f"{stem}_Timeline.csv", index=False)
        print(f"Saved to: {stem}_Timeline.csv")


if __name__ == '__main__':
    main()