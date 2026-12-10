#!/usr/bin/env python3
"""
clean_behavior.py  -  one tidy trial table per participant for the MEGA analyses.

Reads the raw behavioural files of every participant and writes, per
participant, ONE table with one row per trial and named columns: everything
the fMRI analyses need (onsets, trial types, accuracy, response and selection
times, positions, swap partner and grid distance, THINGS similarity, and the
pre-swap / swap / post-swap labels used for decoding). The analysis code reads
only this table (utils/load_trials.m); nothing downstream reads the raw files.

Run it locally, before copying the data to the cluster:

    python3 clean_behavior.py                       # defaults below
    python3 clean_behavior.py --in /path/to/behavior --out /path/to/trials

Defaults (relative to this file, which sits in <MEGA>/used_code/Behaviour/):
    --in   <MEGA>/behavior
    --out  <MEGA>/trials
Then copy the whole output folder to  /data/projects/mega/derivatives/trials/

Only the Python standard library is used. Raw files are never modified.

Input per participant <id> (in --in):
    subject_<id>_session_Training_<Cat>_<date>.csv      training run of <Cat>
    subject_<id>_<Cat>_data_selection.csv                swap runs of <Cat>
    subject_<id>_<Cat>_swap_pairs.csv                    one entry per swap
    subject_<id>_session_Swapping_<Cat>_<date>_selection.csv  (consistency check only)
    participants.tsv (preferred) or participants.csv     'type': category order
<Cat> is Animals or Fruits.

Output (in --out):
    sub-<id>/sub-<id>_trials.tsv   the table, runs 1-6 in order
    trials.json                    what every column means
    all_trials.tsv                 every participant in one table
    cleaning_summary.tsv           one row per participant: runs, counts, status
    cleaning_issues.tsv            every problem found, with severity

Definitions reproduce the previous analysis code exactly:
    run numbers       type 1: Animals = runs 1 (training), 2, 3; Fruits = 4, 5, 6
                      type 2: Fruits  = runs 1, 2, 3;          Animals = 4, 5, 6
    swap runs         the two runs of a data_selection file are separated where
                      flip_time resets (as in label_swap_baseline_trials.m)
    item_code         position of the item in the fixed name list (load_output_tsv.m)
    trial_type        TRAIN | UPDATE (swap_occurred) | POST_SWAP (trial after a
                      correct UPDATE in the same run, if not itself a swap) |
                      NOUPDATE  (load_output_tsv.m)
    swap_label/role   pre-swap baseline / swap / post-swap triplets, scope 'run',
                      swap and post-swap correct (label_swap_baseline_trials.m)
    grid_distance     Grid_Distance from swap_pairs.csv, matched to the swap
                      trial (one entry per swap, in order); 0 = retry/aborted
    same_row          1 if the item's old and new positions are in the same row
                      of the 2x5 grid (run_tail_distance_modulation.m)

Daniel Janko, 2026
"""

import argparse
import csv
import glob
import json
import os
import re
import sys
from collections import Counter, OrderedDict

ANIMALS = ['dolphin', 'camel', 'lion', 'crab', 'possum',
           'kangaroo', 'beaver', 'butterfly', 'starfish', 'alpaca']
FRUITS = ['kiwi', 'raisin', 'plum', 'orange', 'banana',
          'blackberry', 'apple', 'mango', 'coconut', 'watermelon']
NAMES = {'Animals': ANIMALS, 'Fruits': FRUITS}
CATEGORIES = ('Animals', 'Fruits')
NA = 'n/a'
TRAIN_DURATION = '3'
TRAINING_TRIALS_EXPECTED = 40

# Column order and description (written to trials.json)
COLUMNS = OrderedDict([
    ('participant',      'Participant label, sub-<id>.'),
    ('run',              'fMRI run (1-6). Runs 1 and 4 are training runs; 2, 3, 5, 6 swap (testing) runs.'),
    ('run_type',         'training | swap'),
    ('category',         'Stimulus category of the run: Animals | Fruits.'),
    ('run_trial_idx',    'Trial index within the run (1..n), in presentation order.'),
    ('block',            'Block number in the source file (training: block; swap runs: block_number).'),
    ('trial_number',     'Trial number within the block in the source file. Retries repeat a number.'),
    ('item',             'Name of the cued item.'),
    ('item_code',        'Item code 1-10: position of the item in the fixed list of its category.'),
    ('trial_type',       'TRAIN | UPDATE | POST_SWAP | NOUPDATE (definition in the script header).'),
    ('cue_onset_time',   'Cue onset in s from run start. Training: equal to flip_time.'),
    ('flip_time',        'Card flip / feedback onset in s from run start (training: item presentation).'),
    ('duration',         'Event duration for the GLM in s: 3 for training, 0 for swap runs.'),
    ('accuracy',         '1 correct, 0 incorrect; n/a for training.'),
    ('response_time',    'Time from cue disappearance to first button press, s.'),
    ('selection_time',   'Time from first button press to card selection, s.'),
    ('correct_position', 'Grid position (0-9) of the item (training: yes_position).'),
    ('selected_position', 'Grid position (0-9) the participant selected.'),
    ('swap_occurred',    '1 if the item swapped position on this trial (UPDATE), else 0.'),
    ('missed_swap',      '1 if a swap occurred but was not detected, else 0.'),
    ('swap_feedback',    '1 if swap feedback was shown, else 0.'),
    ('steps',            'Presentations of this item since its last swap event; n/a if never swapped.'),
    ('steps_stim1',      'Trials since this item last took part in a swap; n/a if never.'),
    ('swap_partner',     'Item the cued item swapped with (swap trials only).'),
    ('grid_distance',    'Manhattan distance on the 2x5 grid between the swapped items (swap trials only; 0 = retry/aborted swap).'),
    ('same_row',         '1 if the item stayed in the same grid row after the swap, 0 if it changed row (swap trials only).'),
    ('similarity_V1',    'THINGS neural similarity of the swapped items, V1 (swap trials only).'),
    ('similarity_V2',    'THINGS neural similarity of the swapped items, V2 (swap trials only).'),
    ('similarity_V4',    'THINGS neural similarity of the swapped items, V4 (swap trials only).'),
    ('similarity_IT',    'THINGS neural similarity of the swapped items, IT (swap trials only).'),
    ('swap_label',       'Decoding triplets: 1 pre-swap baseline, 2 post-swap, 3 swap, 0 other.'),
    ('swap_pair_id',     'Triplet number within the participant (shared by its baseline, swap and post-swap); 0 other.'),
    ('swap_role',        'baseline | swap | postswap | n/a'),
])

SUMMARY_COLS = ['participant', 'in_participants_tsv', 'type', 'status', 'runs_written',
                'n_run1', 'n_run2', 'n_run3', 'n_run4', 'n_run5', 'n_run6',
                'n_TRAIN', 'n_UPDATE', 'n_POST_SWAP', 'n_NOUPDATE', 'n_triplets',
                'grid_distance_matches_positions', 'n_errors', 'n_warnings']


# ---------------------------------------------------------------- helpers --

def read_table(path):
    """Read a CSV whose delimiter may be ',' or ';' and whose header may hold
    stray spaces or quotes. Returns a list of dicts with stripped keys/values."""
    with open(path, encoding='utf-8-sig', newline='') as f:
        text = f.read()
    first = text.split('\n', 1)[0]
    delim = max(('\t', ';', ','), key=first.count)
    reader = csv.reader(text.splitlines(), delimiter=delim)
    rows = list(reader)
    if not rows:
        return []
    head = [h.strip().strip('"') for h in rows[0]]
    out = []
    for r in rows[1:]:
        if not any(c.strip() for c in r):
            continue
        out.append({head[i]: (r[i].strip() if i < len(r) else '') for i in range(len(head))})
    return out


def to_bool(v):
    s = str(v).strip().lower()
    if s in ('true', '1', 't', 'yes'):
        return 1
    if s in ('false', '0', 'f', 'no'):
        return 0
    return None


def to_float(v):
    s = str(v).strip()
    if s == '' or s.lower() in ('na', 'n/a', 'nan', 'none'):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def num_text(v):
    """Keep the source text of a number (no rounding); n/a if not a number."""
    return str(v).strip() if to_float(v) is not None else NA


def int_text(v):
    x = to_float(v)
    return str(int(round(x))) if x is not None else NA


def bool_text(v):
    b = to_bool(v)
    return NA if b is None else str(b)


class Issues:
    def __init__(self):
        self.items = []

    def add(self, sub, severity, msg):
        self.items.append((sub, severity, msg))

    def count(self, sub, severity):
        return sum(1 for s, sev, _ in self.items if s == sub and sev == severity)


def load_types(in_dir, explicit=None):
    """participant id -> (type, source). participants.tsv wins over .csv."""
    types, listed_tsv, conflicts = {}, set(), []
    files = [explicit] if explicit else [os.path.join(in_dir, 'participants.tsv'),
                                         os.path.join(in_dir, 'participants.csv')]
    for k, f in enumerate(files):
        if not f or not os.path.exists(f):
            continue
        for r in read_table(f):
            pid = re.sub(r'^sub-', '', r.get('participant_id', '').strip())
            t = to_float(r.get('type', ''))
            if not pid or t is None:
                continue
            if f.endswith('.tsv'):
                listed_tsv.add(pid)
            if pid not in types:
                types[pid] = (int(t), os.path.basename(f))
            elif types[pid][0] != int(t):
                conflicts.append((pid, types[pid], (int(t), os.path.basename(f))))
    return types, listed_tsv, conflicts


def run_map(sub_type):
    first, second = ('Animals', 'Fruits') if sub_type == 1 else ('Fruits', 'Animals')
    return {first: (1, [2, 3]), second: (4, [5, 6])}


def segments_by_flip_reset(rows):
    """Run index (0, 1, ...) of each row: a new run starts where flip_time drops."""
    seg, out, prev = 0, [], None
    for r in rows:
        ft = to_float(r.get('flip_time'))
        if prev is not None and ft is not None and ft < prev:
            seg += 1
        out.append(seg)
        if ft is not None:
            prev = ft
    return out


# ------------------------------------------------------- swap-run labels --

def label_triplets(rows, seg, pid_start):
    """Port of label_swap_baseline_trials.m label_one(), scope 'run',
    requireCorrect 'pair'. Returns (label, pair_id, role) lists and next pid."""
    n = len(rows)
    item = [r['displayed_image'].strip().lower() for r in rows]
    is_swap = [to_bool(r['swap_occurred']) == 1 for r in rows]
    blk = [r['block_number'] for r in rows]
    acc = [to_bool(r['accuracy']) == 1 for r in rows]
    is_post = [False] * n
    for i in range(1, n):
        if is_swap[i - 1] and item[i] == item[i - 1] and blk[i] == blk[i - 1]:
            is_post[i] = True
    is_clean = [not is_swap[i] and not is_post[i] for i in range(n)]

    pair = [0] * n
    role = [''] * n
    pid = pid_start
    for g in sorted(set(seg)):
        idx = [i for i in range(n) if seg[i] == g]
        for a in [i for i in idx if is_swap[i]]:
            this = item[a]
            prev_posts = [i for i in idx if is_post[i] and item[i] == this and i < a]
            lo = prev_posts[-1] + 1 if prev_posts else idx[0]
            cand = [i for i in idx if lo <= i < a and is_clean[i] and item[i] == this]
            nxt = [i for i in idx if is_post[i] and item[i] == this and i > a]
            pst = nxt[0] if nxt else None
            if not cand:
                continue
            b = cand[-1]
            if not (acc[a] and pst is not None and acc[pst]):
                continue
            if pair[b] != 0 or (pst is not None and pair[pst] != 0):
                continue
            pid += 1
            pair[b], role[b] = pid, 'baseline'
            pair[a], role[a] = pid, 'swap'
            if pst is not None:
                pair[pst], role[pst] = pid, 'postswap'
    code = {'baseline': 1, 'postswap': 2, 'swap': 3}
    label = [code.get(r, 0) for r in role]
    return label, pair, role, pid


def swap_details(rows, pairs_file, cat, sub, issues):
    """Per swap row: partner, grid_distance, same_row; plus position check."""
    n = len(rows)
    partner, gdist, srow = [NA] * n, [NA] * n, [NA] * n
    checks = [0, 0]   # [n compared, n equal] grid distance vs positions
    swap_idx = [i for i, r in enumerate(rows) if to_bool(r['swap_occurred']) == 1]

    # same_row: old position (this trial) vs position at the item's next
    # appearance, as in run_tail_distance_modulation.m
    def bt(i):
        return (int(to_float(rows[i]['block_number']) or 0), int(to_float(rows[i]['trial_number']) or 0))
    order = sorted(range(n), key=bt)          # stable, like MATLAB sortrows
    pos_in_order = {k: j for j, k in enumerate(order)}
    new_pos = {}
    for k0 in swap_idx:
        img = rows[k0]['displayed_image'].strip().lower()
        b0, t0 = bt(k0)
        for q in order[pos_in_order[k0] + 1:]:
            b, t = bt(q)
            if rows[q]['displayed_image'].strip().lower() == img and (b > b0 or (b == b0 and t > t0)):
                p1, p2 = to_float(rows[k0]['correct_position']), to_float(rows[q]['correct_position'])
                if p1 is not None and p2 is not None:
                    srow[k0] = str(int(int(p1) // 5 == int(p2) // 5))
                    new_pos[k0] = (int(p1), int(p2))
                break

    if not os.path.exists(pairs_file):
        issues.add(sub, 'error', '%s: swap_pairs file missing - no swap partner / grid distance' % cat)
        return partner, gdist, srow, checks
    raw = list(csv.reader(open(pairs_file, encoding='utf-8-sig')))
    tab = {r[0].strip().strip('"'): [c.strip().strip('"') for c in r[1:]] for r in raw[1:] if r}
    need = ['Cue', 'Shown', 'Trial', 'Block', 'Grid_Distance']
    if any(k not in tab for k in need):
        issues.add(sub, 'error', '%s: swap_pairs file lacks rows %s' % (cat, [k for k in need if k not in tab]))
        return partner, gdist, srow, checks
    entries = list(zip(tab['Cue'], tab['Shown'], tab['Trial'], tab['Block'], tab['Grid_Distance']))

    def matches(i, e):
        cue, _, trial, block, _ = e
        r = rows[i]
        return (cue.lower() == r['displayed_image'].strip().lower()
                and to_float(trial) == to_float(r['trial_number'])
                and to_float(block) == to_float(r['block_number']))

    if len(entries) == len(swap_idx) and all(matches(i, e) for i, e in zip(swap_idx, entries)):
        assign = list(zip(swap_idx, entries))
    else:
        issues.add(sub, 'warning', '%s: %d swap trials vs %d swap_pairs entries, or order differs - '
                   'matched by block, trial and item instead' % (cat, len(swap_idx), len(entries)))
        used, assign = set(), []
        for i in swap_idx:
            hit = next((j for j, e in enumerate(entries) if j not in used and matches(i, e)), None)
            if hit is None:
                issues.add(sub, 'warning', '%s: swap at block %s trial %s (%s) has no swap_pairs entry'
                           % (cat, rows[i]['block_number'], rows[i]['trial_number'], rows[i]['displayed_image']))
                continue
            used.add(hit)
            assign.append((i, entries[hit]))
    for i, (cue, shown, trial, block, gd) in assign:
        partner[i] = shown.lower() if shown else NA
        gdist[i] = int_text(gd)
        if i in new_pos and gdist[i] not in (NA, '0'):
            p1, p2 = new_pos[i]
            manh = abs(p1 // 5 - p2 // 5) + abs(p1 % 5 - p2 % 5)
            checks[0] += 1
            checks[1] += int(manh == int(gdist[i]))
    return partner, gdist, srow, checks


# --------------------------------------------------------- per participant --

def clean_participant(sid, in_dir, sub_type, issues):
    sub = 'sub-' + sid
    rows_out = []
    match_checks = [0, 0]
    triplet_id = 0
    runs = run_map(sub_type)

    for cat in CATEGORIES:
        names = NAMES[cat]
        train_run, swap_runs = runs[cat]

        # ---------------- training run
        tr = sorted(glob.glob(os.path.join(in_dir, 'subject_%s_session_Training_%s_*.csv' % (sid, cat))))
        if not tr:
            issues.add(sub, 'error', '%s: no training file - run %d missing' % (cat, train_run))
        else:
            if len(tr) > 1:
                issues.add(sub, 'warning', '%s: %d training files, using %s' % (cat, len(tr), os.path.basename(tr[0])))
            T = read_table(tr[0])
            learn = [r for r in T if r.get('phase', '').strip().lower() == 'learning']
            if len(learn) != len(T):
                issues.add(sub, 'warning', '%s training: %d rows with phase other than learning dropped'
                           % (cat, len(T) - len(learn)))
            if len(learn) != TRAINING_TRIALS_EXPECTED:
                issues.add(sub, 'warning', '%s training: %d trials (expected %d)'
                           % (cat, len(learn), TRAINING_TRIALS_EXPECTED))
            prev = None
            for k, r in enumerate(learn, 1):
                it = r.get('item', '').strip().lower()
                if it not in names:
                    issues.add(sub, 'error', '%s training trial %d: unknown item "%s"' % (cat, k, it))
                ft = to_float(r.get('flip_time'))
                if ft is None:
                    issues.add(sub, 'error', '%s training trial %d: no flip_time' % (cat, k))
                elif prev is not None and ft <= prev:
                    issues.add(sub, 'warning', '%s training trial %d: flip_time not increasing' % (cat, k))
                prev = ft if ft is not None else prev
                rows_out.append({
                    'participant': sub, 'run': str(train_run), 'run_type': 'training',
                    'category': cat, 'run_trial_idx': str(k),
                    'block': int_text(r.get('block')), 'trial_number': int_text(r.get('trial')),
                    'item': it, 'item_code': str(names.index(it) + 1) if it in names else NA,
                    'trial_type': 'TRAIN',
                    'cue_onset_time': num_text(r.get('flip_time')), 'flip_time': num_text(r.get('flip_time')),
                    'duration': TRAIN_DURATION,
                    'correct_position': int_text(r.get('yes_position')),
                    'swap_label': '0', 'swap_pair_id': '0', 'swap_role': NA,
                })

        # ---------------- swap runs
        ds = os.path.join(in_dir, 'subject_%s_%s_data_selection.csv' % (sid, cat))
        if not os.path.exists(ds):
            issues.add(sub, 'error', '%s: no data_selection file - runs %d and %d missing'
                       % (cat, swap_runs[0], swap_runs[1]))
            continue
        D = read_table(ds)
        need = ['block_number', 'trial_number', 'cue_onset_time', 'flip_time', 'displayed_image',
                'accuracy', 'swap_occurred', 'response_time', 'selection_time', 'correct_position']
        miss = [c for c in need if c not in (D[0] if D else {})]
        if miss:
            issues.add(sub, 'error', '%s data_selection: missing column(s) %s - swap runs skipped' % (cat, miss))
            continue

        # consistency with the raw session file
        ses = sorted(glob.glob(os.path.join(in_dir, 'subject_%s_session_Swapping_%s_*_selection.csv' % (sid, cat))))
        if ses:
            S = read_table(ses[0])
            same = len(S) == len(D) and all(
                to_float(a.get('flip_time')) is not None and to_float(b.get('flip_time')) is not None
                and abs(to_float(a['flip_time']) - to_float(b['flip_time'])) < 1e-4
                for a, b in zip(S, D))
            if not same:
                issues.add(sub, 'warning', '%s: data_selection (%d rows) differs from the session file %s '
                           '(%d rows); data_selection used' % (cat, len(D), os.path.basename(ses[0]), len(S)))

        seg = segments_by_flip_reset(D)
        nseg = max(seg) + 1 if seg else 0
        if nseg < 2:
            issues.add(sub, 'error', '%s: only %d swap run(s) found (flip_time never resets) - run %d missing'
                       % (cat, nseg, swap_runs[1]))
        if nseg > 2:
            issues.add(sub, 'error', '%s: %d swap runs found (expected 2); rows after run %d dropped'
                       % (cat, nseg, swap_runs[1]))

        label, pair, role, triplet_id = label_triplets(D, seg, triplet_id)
        partner, gdist, srow, chk = swap_details(D, os.path.join(in_dir, 'subject_%s_%s_swap_pairs.csv' % (sid, cat)),
                                                 cat, sub, issues)
        match_checks[0] += chk[0]
        match_checks[1] += chk[1]

        for s in range(min(nseg, 2)):
            run = swap_runs[s]
            idx = [i for i in range(len(D)) if seg[i] == s]
            prev_swap_correct = False
            for k, i in enumerate(idx, 1):
                r = D[i]
                it = r['displayed_image'].strip().lower()
                if it not in names:
                    issues.add(sub, 'error', '%s run %d trial %d: unknown item "%s"' % (cat, run, k, it))
                sw = to_bool(r['swap_occurred'])
                acc = to_bool(r['accuracy'])
                if sw == 1:
                    ttype = 'UPDATE'
                elif prev_swap_correct:
                    ttype = 'POST_SWAP'
                else:
                    ttype = 'NOUPDATE'
                prev_swap_correct = (sw == 1 and acc == 1)
                cue, flip = to_float(r['cue_onset_time']), to_float(r['flip_time'])
                if cue is not None and flip is not None and cue > flip:
                    issues.add(sub, 'warning', '%s run %d trial %d: cue after feedback' % (cat, run, k))
                is_sw = sw == 1
                rows_out.append({
                    'participant': sub, 'run': str(run), 'run_type': 'swap', 'category': cat,
                    'run_trial_idx': str(k),
                    'block': int_text(r['block_number']), 'trial_number': int_text(r['trial_number']),
                    'item': it, 'item_code': str(names.index(it) + 1) if it in names else NA,
                    'trial_type': ttype,
                    'cue_onset_time': num_text(r['cue_onset_time']), 'flip_time': num_text(r['flip_time']),
                    'duration': '0',
                    'accuracy': bool_text(r['accuracy']),
                    'response_time': num_text(r['response_time']),
                    'selection_time': num_text(r['selection_time']),
                    'correct_position': int_text(r['correct_position']),
                    'selected_position': int_text(r.get('selected_position', '')),
                    'swap_occurred': bool_text(r['swap_occurred']),
                    'missed_swap': bool_text(r.get('missed_swap', '')),
                    'swap_feedback': bool_text(r.get('swap_feedback', '')),
                    'steps': int_text(r.get('steps', '')),
                    'steps_stim1': int_text(r.get('steps_stim1', '')),
                    'swap_partner': partner[i] if is_sw else NA,
                    'grid_distance': gdist[i] if is_sw else NA,
                    'same_row': srow[i] if is_sw else NA,
                    'similarity_V1': num_text(r.get('neural_similarity_V1', '')) if is_sw else NA,
                    'similarity_V2': num_text(r.get('neural_similarity_V2', '')) if is_sw else NA,
                    'similarity_V4': num_text(r.get('neural_similarity_V4', '')) if is_sw else NA,
                    'similarity_IT': num_text(r.get('neural_similarity_IT', '')) if is_sw else NA,
                    'swap_label': str(label[i]), 'swap_pair_id': str(pair[i]),
                    'swap_role': role[i] if role[i] else NA,
                })

    for r in rows_out:
        for c in COLUMNS:
            r.setdefault(c, NA)
    rows_out.sort(key=lambda r: (int(r['run']), int(r['run_trial_idx'])))
    return rows_out, match_checks


def write_tsv(path, rows, cols):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, NA) for c in cols])


# ------------------------------------------------------------------- main --

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    mega = os.path.dirname(os.path.dirname(here))
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--in', dest='in_dir', default=os.path.join(mega, 'behavior'),
                    help='folder with the raw behavioural files (default: %(default)s)')
    ap.add_argument('--out', dest='out_dir', default=os.path.join(mega, 'trials'),
                    help='output folder (default: %(default)s)')
    ap.add_argument('--participants', default=None,
                    help='participants file with a type column (default: participants.tsv, '
                         'then participants.csv, in --in)')
    ap.add_argument('--subjects', nargs='*', default=None,
                    help='only these participant ids (default: every id with files)')
    args = ap.parse_args()

    in_dir, out_dir = os.path.abspath(args.in_dir), os.path.abspath(args.out_dir)
    if not os.path.isdir(in_dir):
        sys.exit('Input folder not found: %s' % in_dir)
    if os.path.abspath(out_dir) == os.path.abspath(in_dir):
        sys.exit('--out must differ from --in (raw files are never overwritten).')

    types, listed_tsv, conflicts = load_types(in_dir, args.participants)
    ids = sorted({re.match(r'subject_([^_]+)_', os.path.basename(f)).group(1)
                  for f in glob.glob(os.path.join(in_dir, 'subject_*'))})
    if args.subjects:
        ids = [i for i in ids if i in set(re.sub(r'^sub-', '', s) for s in args.subjects)]

    issues = Issues()
    for pid, a, b in conflicts:
        issues.add('sub-' + pid, 'warning', 'type %d in %s but %d in %s - %s used'
                   % (a[0], a[1], b[0], b[1], a[1]))
    summary, everything = [], []
    for sid in ids:
        sub = 'sub-' + sid
        if sid not in types:
            issues.add(sub, 'error', 'no type in participants.tsv/.csv - category order unknown, not written')
            summary.append({'participant': sub, 'in_participants_tsv': str(int(sid in listed_tsv)),
                            'type': NA, 'status': 'not written', 'runs_written': ''})
            continue
        sub_type, src = types[sid]
        if sid not in listed_tsv:
            issues.add(sub, 'info', 'not in participants.tsv (type taken from %s)' % src)
        rows, chk = clean_participant(sid, in_dir, sub_type, issues)
        if not rows:
            summary.append({'participant': sub, 'in_participants_tsv': str(int(sid in listed_tsv)),
                            'type': str(sub_type), 'status': 'not written', 'runs_written': ''})
            continue
        write_tsv(os.path.join(out_dir, sub, sub + '_trials.tsv'), rows, list(COLUMNS))
        everything += rows
        runs = Counter(r['run'] for r in rows)
        tt = Counter(r['trial_type'] for r in rows)
        n_err, n_warn = issues.count(sub, 'error'), issues.count(sub, 'warning')
        rec = {'participant': sub, 'in_participants_tsv': str(int(sid in listed_tsv)),
               'type': str(sub_type),
               'status': 'ok' if n_err == 0 and n_warn == 0 else ('check' if n_err == 0 else 'incomplete'),
               'runs_written': ' '.join(sorted(runs, key=int)),
               'n_triplets': str(len({r['swap_pair_id'] for r in rows if r['swap_pair_id'] not in ('0', NA)})),
               'grid_distance_matches_positions': ('%d/%d' % (chk[1], chk[0])) if chk[0] else NA,
               'n_errors': str(n_err), 'n_warnings': str(n_warn)}
        for k in range(1, 7):
            rec['n_run%d' % k] = str(runs.get(str(k), 0))
        for t in ('TRAIN', 'UPDATE', 'POST_SWAP', 'NOUPDATE'):
            rec['n_' + t] = str(tt.get(t, 0))
        summary.append(rec)

    os.makedirs(out_dir, exist_ok=True)
    write_tsv(os.path.join(out_dir, 'all_trials.tsv'), everything, list(COLUMNS))
    write_tsv(os.path.join(out_dir, 'cleaning_summary.tsv'), summary, SUMMARY_COLS)
    write_tsv(os.path.join(out_dir, 'cleaning_issues.tsv'),
              [{'participant': s, 'severity': v, 'message': m} for s, v, m in issues.items],
              ['participant', 'severity', 'message'])
    side = OrderedDict((c, {'Description': d}) for c, d in COLUMNS.items())
    side['_source'] = {'Description': 'Written by clean_behavior.py from %s. Missing values: n/a.' % in_dir}
    with open(os.path.join(out_dir, 'trials.json'), 'w') as f:
        json.dump(side, f, indent=2)

    # console summary
    print('MEGA behaviour cleaning: %s -> %s' % (in_dir, out_dir))
    print('%-10s %-4s %-5s %-11s %-12s %s' % ('participant', 'tsv', 'type', 'status', 'runs', 'trials'))
    for s in summary:
        n = sum(int(s.get('n_run%d' % k, 0) or 0) for k in range(1, 7))
        print('%-10s %-4s %-5s %-11s %-12s %d' % (s['participant'], s['in_participants_tsv'], s['type'],
                                                  s['status'], s['runs_written'], n))
    sev = Counter(v for _, v, _ in issues.items)
    print('\n%d participants written, %d errors, %d warnings, %d notes -> cleaning_issues.tsv'
          % (sum(1 for s in summary if s['status'] != 'not written'),
             sev.get('error', 0), sev.get('warning', 0), sev.get('info', 0)))


if __name__ == '__main__':
    main()
