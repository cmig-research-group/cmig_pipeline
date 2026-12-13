#!/usr/bin/env python
"""
cmig_compile_bids_tabdat.py

Compile the per-session tabulated data under one or more BIDS derivatives
trees into one TSV per table, in the layout of the release's
rawdata/phenotype/<table>.tsv.

Public function
---------------
compile_bids_tabdat(rootdirs, outdir, phenotype_dir,
                    sublist=None, seslist=None, id_events_file=None,
                    series_outdir=None, tables='all', forceflag=False,
                    verbose=True, nprocs=8, spill=True, spill_dir=None,
                    spill_compress=True, spill_min_free=SPILL_MIN_FREE,
                    stall_timeout=30)

  With id_events_file, an id_events release csv, only the visits it lists
  (its participant_id and session_id columns) are compiled. The csv may
  also have 0/1 columns (VISIT_COLS) named smri, fmri, dmri and rawqc: a 0
  leaves out the visit's values of that column, so that they can wait for
  their processing while the rest are compiled; a missing column (as in
  the release id_events) includes every visit's values of that column. A
  value's column (value_column) is rawqc for the raw QC tables
  (RAWQC_PREFIX: every mr_y_qc__raw__* table, e.g. mr_y_qc__raw__dmri,
  mr_y_qc__raw__event, mr_y_qc__raw__tfmri__mid, mr_y_qc__raw__series,
  mr_y_qc__raw__man__series and its __review), whatever their other
  components; otherwise that of the first modality component of a
  session-level column name (MODALITY_TOKENS: smri, t1, t2, fsurf; fmri,
  tfmri, rsfmri, bold; dmri, dti, rsi), e.g. mr_y_smri__*,
  mr_y_qc__post__man__fsurf (smri), mr_y_tfmri__* (the beh tables too),
  mr_y_rsfmri__*, mr_y_qc__post__man__fmri (fmri), mr_y_dti__*,
  mr_y_rsi__*, mr_y_qc__post__man__dmri (dmri), and column by column in
  mr_y_qc__mot and mr_y_qc__post__aut; or, for a row of another
  series-level table (row_column), that of its filename's folder (anat/
  smri, func/ fmri, dwi/ dmri; fmap/ by its acq entity: acq-dwi dmri,
  acq-func fmri). A value with none, e.g. mr_y_adm__info, is always
  included. A table row left with no values is not written.

  Reads every sub-*/ses-*/[<modality>/]*.tsv under each rootdir, except the
  *_status.tsv and the *_corrmat.tsv (ROI-by-ROI matrices, released as
  concatenated mat files rather than tables). A task's _behavioral.tsv,
  which carries no participant_id or session_id (they are taken from its
  path), is read from func/ when there is one (selected runs with a scan),
  else from beh/; never both.

  Session-level files, one row per session, are joined on participant_id
  and session_id. Each column goes to the table whose release json lists it.
  A file no column of which the json lists is a table of its own, named for
  its columns' shared prefix, e.g. mr_y_tfmri__mid__var__gp, unless a table
  that name begins with already holds columns of its family. Otherwise a
  column no json lists goes to the longest table name it begins with,
  followed by '_' or '__', among the release tables and the new ones, a new
  table being named for the shared prefix of a file's columns that begin
  with no release table name; these are placed after every file is read, so
  a new table made from one file takes the matching columns of every other.
  The new 8.0 modality-level tables (NEW_TABLES), e.g. mr_y_qc__raw__fmri,
  take part in this routing as the release tables do, so that
  mr_y_qc__raw__fmri__fm__* goes to mr_y_qc__raw__fmri, as
  mr_y_qc__raw__dmri__fm__* goes to mr_y_qc__raw__dmri.

  A tfMRI var or gpnet corr column's __resid or __task component (from the
  desc-residual and desc-taskpred files) is left out of its table name, so
  that, e.g., mr_y_tfmri__mid__var__resid__aseg__* goes to
  mr_y_tfmri__mid__var__aseg and mr_y_tfmri__mid__corr__gpnet__aseg__task__*
  to mr_y_tfmri__mid__corr__gpnet__aseg, with the plain file's columns.

  Series-level files, one row per scan, are those carrying a filename column
  (rawqc's per-series TSVs, pc's desc-series_pc, pcqc's desc-series_pcqc,
  the manual raw QC consensus desc-series_manualrawqc). Their rows, of every
  modality, are joined on participant_id, session_id and filename into one
  table per series table name (series_table), from the file's column names:
  mr_y_qc__raw__series for rawqc, pc and pcqc, mr_y_qc__post__series for
  postqc, mr_y_qc__raw__man__series for the manual raw QC consensus. The
  files' entity columns (acq, acq_time, dir, modality, rec, run, task) are
  kept as columns. The release has no series-level tables.

  The manual QC per-reviewer files are routed by file name:
  desc-reviews_manualrawqc (or the older desc-manualrawqc_qc) to
  mr_y_qc__raw__man__series__review, keyed on participant_id, session_id,
  filename and reviewer_id; desc-<modality>_manualpostqc (or the older
  desc-manualpostqc<modality>_qc) to mr_y_qc__post__man__<modality>__review,
  keyed on participant_id, session_id and reviewer_id. A per-reviewer file
  without its table's column names (an old desc-manualpostqc_qc, or a
  desc-manualrawqc_qc with the short names), written before the rename and
  rewritten by the tools that write them, is skipped and reported.

  The series and per-reviewer tables are written to series_outdir, default
  outdir.

  tables selects the tables written: 'session' only the session-level ones
  (into outdir), 'series' only the series-level and per-reviewer ones (into
  series_outdir), 'all' (default) both. Every file is still read; a table
  of the other kind is neither written nor reported, nor are its conflicts
  counted.

  Each table is written with the release's column order first and new
  columns after, rows sorted by participant_id and session_id (and
  filename). Values are written as read, less the quoting and padding of
  the MATLAB-written TSVs. A column two files give different values for is
  a conflict: the first value is kept and errcode is set.

  Writes <outdir>/compile_tabdat_report.txt: the tables requested;
  series_outdir, when not outdir; per table, its rows, the release columns
  present and missing, and the new columns; the columns no rule could
  place; every conflict; and, with id_events_file, the visits under the
  rootdirs that it does not list and, with 0/1 columns, the visits and
  columns with a 0 (whose inclusion flags, from cmig_set_imgincl_abcd.py,
  are then 0 where they need the values left out).

  A file listed but gone when it is read (removed by a module rerun on the
  session while the compile runs) is skipped with a warning and listed in
  the report; the other read errors stop the compile.

  The sessions are read by nprocs worker processes (default 8; 1 reads
  them in this process), each listing, reading and routing one session at
  a time; their results are taken in session order, so the tables and the
  report do not depend on nprocs. When no session finishes in
  stall_timeout minutes (default 30; a hung NFS read, a worker killed),
  the sessions waited on are printed and the process exits at once with
  status 1 (os._exit: a worker in an uninterruptible read cannot be
  joined), before any table is written.

  With spill (default), each table's values are appended, as they are
  read, to a file of its own in a new directory under spill_dir (default
  $SCRATCHROOT; none: an error), zlib-compressed with spill_compress
  (default), and each table is then assembled alone, so the memory needed
  grows with the largest table rather than with the number of visits; the
  spill directory is removed at the end. spill_dir must have spill_min_free
  GB free at the start. spill=False keeps every table in memory.

  Returns (written, errcode, errmsg), where written maps each table name to
  its output path.

Created:  09/28/2026 by Don Hagler
Prev mod: 09/29/2026 by Don Hagler
Prev mod: 10/05/2026 by Don Hagler
Prev mod: 10/09/2026 by Don Hagler
Prev mod: 11/04/2026 by Don Hagler
Prev mod: 11/06/2026 by Don Hagler
Prev mod: 11/11/2026 by Don Hagler
Prev mod: 11/13/2026 by Don Hagler
Prev mod: 11/15/2026 by Don Hagler
Prev mod: 11/18/2026 by Don Hagler
Prev mod: 11/21/2026 by Don Hagler
Prev mod: 12/02/2026 by Don Hagler
Last mod: 12/09/2026 by Don Hagler
"""
from __future__ import print_function
import argparse
import collections
import csv
import glob
import json
import multiprocessing
import os
import pickle
import re
import resource
import shutil
import signal
import struct
import sys
import tempfile
import time
import zlib

SCRIPTNAME = os.path.basename(__file__)

TABLE_PREFIX = 'mr_y_'
SERIES_TABLE = 'mr_y_qc__raw__series'
# new 8.0 modality-level tables, routed like the release tables
NEW_TABLES = ['mr_y_qc__raw__fmri']
KEYS = ['participant_id', 'session_id']
SERIES_KEY = 'filename'
REPORT_NAME = 'compile_tabdat_report.txt'
# the tables argument: which kind of table is written
TABLE_CHOICES = ['all', 'session', 'series']
NA = 'n/a'
EMPTY = ('', NA)
# the spill: GB free in spill_dir at the start; a table's buffer and all
#   buffers written out at these sizes (bytes in memory, estimated)
SPILL_MIN_FREE = 50
SPILL_TABLE_BYTES = 4 * 1024 ** 2
SPILL_TOTAL_BYTES = 256 * 1024 ** 2
SPILL_PROTOCOL = 4
SPILL_FRAME = struct.Struct('<Q')
# a progress line every this many sessions
PROGRESS_EVERY = 500
# sessions submitted ahead of the one being taken, per reader process
READ_AHEAD = 4

def _msg(verbose, text):
    if verbose:
        print('{}: {}'.format(SCRIPTNAME, text))
        sys.stdout.flush()


def load_release_tables(phenotype_dir):
    """Return (col2tab, tab2cols) from the release's per-table json."""
    col2tab = {}
    tab2cols = {}
    for fname in sorted(glob.glob(os.path.join(phenotype_dir,
                                               TABLE_PREFIX + '*.json'))):
        table = os.path.splitext(os.path.basename(fname))[0]
        with open(fname) as fid:
            entries = json.load(fid)
        cols = [k for k in entries if k != 'MeasurementToolMetadata']
        tab2cols[table] = cols
        for col in cols:
            col2tab[col] = table
    return col2tab, tab2cols


BEHAV_SUFFIX = '_behavioral.tsv'
# not tabulated data: module status and ROI-by-ROI matrices
SKIP_SUFFIXES = ('_status.tsv', '_corrmat.tsv')

# the manual QC per-reviewer files, by file name, then by the older names the
#   review tools convert on their next save: (pattern, table, keys); the
#   table's '{}' takes the pattern's group, the modality (desc-session is the
#   consensus, not a per-reviewer file)
REVIEW_KEY = 'reviewer_id'
REVIEW_FILES = [
    (r'_desc-reviews_manualrawqc\.tsv$', 'mr_y_qc__raw__man__series__review',
     KEYS + [SERIES_KEY, REVIEW_KEY]),
    (r'_desc-(?!session_)([a-z0-9]+)_manualpostqc\.tsv$',
     'mr_y_qc__post__man__{}__review', KEYS + [REVIEW_KEY]),
    (r'_desc-manualrawqc_qc\.tsv$', 'mr_y_qc__raw__man__series__review',
     KEYS + [SERIES_KEY, REVIEW_KEY]),
    (r'_desc-manualpostqc([a-z0-9]+)_qc\.tsv$',
     'mr_y_qc__post__man__{}__review', KEYS + [REVIEW_KEY]),
    (r'_desc-manualpostqc_qc\.tsv$', None, None),
]


# the 0/1 columns of an id_events csv: a 0 leaves out the visit's values
#   of that column (value_column, row_column)
VISIT_COLS = ['smri', 'fmri', 'dmri', 'rawqc']
# the raw QC tables (rawqc, pc, pcqc; manual raw QC): every value rawqc,
#   whatever its other components
RAWQC_PREFIX = TABLE_PREFIX + 'qc__raw__'
# a session-level column's modality: that of its first component (after
#   mr_y_, or after '__', and followed by '_', '__' or the end) in
#   MODALITY_TOKENS; e.g. not the rsi of rsierr_*
MODALITY_TOKENS = {
    'smri': ['smri', 't1', 't2', 'fsurf'],
    'fmri': ['fmri', 'tfmri', 'rsfmri', 'bold'],
    'dmri': ['dmri', 'dti', 'rsi'],
}
TOKEN_MODALITY = dict((t, m) for m, toks in MODALITY_TOKENS.items()
                      for t in toks)
MODALITY_COL = re.compile(r'(?:^' + TABLE_PREFIX + r'|__)(' +
                          '|'.join(sorted(TOKEN_MODALITY, key=len,
                                          reverse=True)) +
                          r')(?=__|_|$)')
# a series row's modality: its filename's folder, or for fmap/ the folder
#   its acq entity names
MODALITY_DIRS = {'anat': 'smri', 'func': 'fmri', 'dwi': 'dmri'}


def read_id_events(fname):
    """(visits, left): the (participant_id, session_id) of every visit in an
    id_events release csv, which lists every kind of visit, imaging or not;
    and, for each of its 0/1 columns (VISIT_COLS), the visits with a 0
    there, {column: set of visits}."""
    visits = set()
    left = {}
    with open(fname) as fid:
        reader = csv.DictReader(fid)
        if not reader.fieldnames or not set(KEYS) <= set(reader.fieldnames):
            raise ValueError('{} has no {} columns'.format(
                fname, ' and '.join(KEYS)))
        vcols = [m for m in VISIT_COLS if m in reader.fieldnames]
        for m in vcols:
            left[m] = set()
        for row in reader:
            key = (row['participant_id'].strip(), row['session_id'].strip())
            visits.add(key)
            for m in vcols:
                val = (row[m] or '').strip()
                if val == '0':
                    left[m].add(key)
                elif val != '1':
                    raise ValueError('{}: {} {} has {} {}, not 0 or 1'.format(
                        fname, key[0], key[1], m, val or '(empty)'))
    return visits, left


def value_column(col):
    """The id_events column (VISIT_COLS) of a session-level column: rawqc
    for a raw QC table's (RAWQC_PREFIX), else its modality (MODALITY_COL),
    or None."""
    if col.startswith(RAWQC_PREFIX):
        return 'rawqc'
    m = MODALITY_COL.search(col)
    return TOKEN_MODALITY[m.group(1)] if m else None


def row_column(filename, table):
    """The id_events column (VISIT_COLS) of a series-level row of table:
    rawqc for a raw QC table (RAWQC_PREFIX), else the modality of its
    filename (relative to the session), or None."""
    if table.startswith(RAWQC_PREFIX):
        return 'rawqc'
    folder = filename.split('/', 1)[0]
    if folder == 'fmap':
        m = re.search(r'_acq-([A-Za-z0-9]+)', filename)
        return MODALITY_DIRS.get(m.group(1)) if m else None
    return MODALITY_DIRS.get(folder)


class VisitColFilter(object):
    """The values of a visit compiled: every one, except those of a column
    (VISIT_COLS) whose id_events value is 0 for the visit (left)."""

    def __init__(self, left=None):
        self.left = dict((m, v) for m, v in (left or {}).items() if v)
        self.lvisits = set()
        for v in self.left.values():
            self.lvisits |= v
        self.out = dict((m, set()) for m in self.left)  # visits left out
        self.col_vcol = {}

    def allows(self, key, vcol):
        if vcol is None or key not in self.left.get(vcol, ()):
            return True
        self.out[vcol].add(key)
        return False

    def values(self, key, values):
        """values, less those of the columns left out for key; None when
        every one of them was left out."""
        if key not in self.lvisits:
            return values
        kept = {}
        for col, val in values.items():
            vcol = self.col_vcol.get(col, '')
            if vcol == '':
                vcol = self.col_vcol[col] = value_column(col)
            if self.allows(key, vcol):
                kept[col] = val
        if values and not kept:
            return None
        return kept


def find_sessions(rootdir, sublist=None, seslist=None, visits=None,
                  left_out=None):
    """(participant_id, session_id, sesdir) of every session under rootdir.

    With visits, a set of (participant_id, session_id), a session not in it
    is skipped and appended to left_out as (participant_id, session_id,
    rootdir).
    """
    sessions = []
    for sesdir in sorted(glob.glob(os.path.join(rootdir, 'sub-*', 'ses-*'))):
        pid = os.path.basename(os.path.dirname(sesdir))
        sid = os.path.basename(sesdir)
        if sublist and pid not in sublist:
            continue
        if seslist and sid not in seslist:
            continue
        if visits is not None and (pid, sid) not in visits:
            if left_out is not None:
                left_out.append((pid, sid, rootdir))
            continue
        sessions.append((pid, sid, sesdir))
    return sessions


def session_files(sesdir):
    """Every tabulated TSV of a session.

    A task's _behavioral.tsv may be in func/ (runs with a scan) and beh/
    (without); the func/ one is the session's, the beh/ one only when there
    is no func/ one, so the two never meet in one row.
    """
    files = []
    fnames = sorted(glob.glob(os.path.join(sesdir, '*.tsv')) +
                    glob.glob(os.path.join(sesdir, '*', '*.tsv')))
    func_behav = set(os.path.basename(f) for f in fnames
                     if f.endswith(BEHAV_SUFFIX) and
                     os.path.basename(os.path.dirname(f)) == 'func')
    for fname in fnames:
        base = os.path.basename(fname)
        if base.endswith(SKIP_SUFFIXES):
            continue
        if (base.endswith(BEHAV_SUFFIX) and base in func_behav and
                os.path.basename(os.path.dirname(fname)) == 'beh'):
            continue
        files.append(fname)
    return files


def find_session_files(rootdir, sublist=None, seslist=None, visits=None,
                       left_out=None):
    """(participant_id, session_id, fname) of every tabulated TSV of every
    session under rootdir (find_sessions, session_files)."""
    return [(pid, sid, fname) for pid, sid, sesdir in
            find_sessions(rootdir, sublist, seslist, visits, left_out)
            for fname in session_files(sesdir)]


def read_tsv(fname):
    """Header and rows of a TSV, less MATLAB's quoting and padding."""
    with open(fname) as fid:
        rows = list(csv.reader(fid, delimiter='\t'))
    if not rows:
        return [], []
    header = [h.strip().strip('"') for h in rows[0]]
    body = [[v.strip().strip('"') for v in row] for row in rows[1:] if row]
    return header, body


# a component left out of the table name: tfMRI var and gpnet corr of the
#   residual and task-predicted time series share the plain tables
TABLE_DROP_COMPONENTS = [
    re.compile(r'^(mr_y_tfmri__[a-z]+__var)__(?:resid|task)__'),
    re.compile(r'^(mr_y_tfmri__[a-z]+__corr__gpnet(?:__aseg)?)__(?:resid|task)__'),
]


def table_col(col):
    """The name a column's table is chosen by: col, less a component the
    table name leaves out (TABLE_DROP_COMPONENTS)."""
    for pattern in TABLE_DROP_COMPONENTS:
        m = pattern.match(col)
        if m:
            return m.group(1) + '__' + col[m.end():]
    return col


def shared_prefix_table(cols):
    """A table name from the shared prefix of a file's columns, or None.

    Each column's statistic suffix, a last part after a single '_' (_mean,
    _sum), comes off first, so that a table-level column such as
    <table>_mean names the table itself rather than cutting it short. If the
    shared prefix is then one of those stems, and others extend it, it is the
    table; otherwise it is cut back to its last '__'. It must keep at least two components after
    mr_y_, e.g. mr_y_tfmri__mid__var__gp.
    """
    cols = [table_col(c) for c in cols if c.startswith(TABLE_PREFIX)]
    if not cols:
        return None
    stems = [re.sub(r'(?<=[^_])_[A-Za-z0-9]+$', '', c) for c in cols]
    prefix = os.path.commonprefix(stems)
    if '__' not in prefix:
        return None
    if prefix in stems and any(t.startswith(prefix + '__') for t in stems):
        table = prefix
    elif prefix.endswith('__'):
        table = prefix[:-2]
    else:
        table = prefix[:prefix.rfind('__')]
    if table.count('__') < 1:
        return None
    return table


def series_table(cols):
    """The series table of a series file, from its column names.

    The first mr_y_ column up to its first __series (followed by '_' or the
    end of the name) names the table, e.g. mr_y_qc__raw__series (rawqc, pc,
    pcqc), mr_y_qc__post__series (postqc) or mr_y_qc__raw__man__series
    (manual raw QC). A column with no __series gives its first two parts, the
    family, and the table <family>__series, as for the old
    mr_y_qc__post__aut__<modality>__ names of postqc.
    """
    for col in cols:
        if not col.startswith(TABLE_PREFIX):
            continue
        m = re.match(r'^(.+?__series)(?:_|$)', col)
        if m:
            return m.group(1)
        if col.count('__') >= 2:
            return '__'.join(col.split('__')[:2]) + '__series'
    return SERIES_TABLE


def review_table(fname, cols):
    """(table, keys, reason) of a manual QC per-reviewer file, by its name:
    (None, None, None) for any other file; (None, None, reason) for one to
    skip, without its table's column names."""
    base = os.path.basename(fname)
    for pattern, table, keys in REVIEW_FILES:
        m = re.search(pattern, base)
        if not m:
            continue
        if table is None:
            return None, None, 'old per-reviewer file'
        table = table.format(*m.groups())
        if not set(keys) <= set(cols) or \
                not any(c.startswith(table + '_') for c in cols):
            return None, None, 'no {} columns (old names)'.format(table)
        return table, keys, None
    return None, None, None


def longest_table(col, tables):
    """The longest of tables (a set) that col begins with, then '_', or None.

    '_' covers both a component, as in <table>__<roi>__lh_mean, and a
    table-level suffix, as in <table>_mean. Each prefix of col ending before
    a '_' is looked up, longest first.
    """
    i = col.rfind('_')
    while i > 0:
        if col[:i] in tables:
            return col[:i]
        i = col.rfind('_', 0, i)
    return None


class Router(object):
    """Assigns session-level columns to tables.

    A column the release json lists goes to its table at once. The rest wait
    until every file is read (defer), then go to the longest release or new
    table they begin with (place).
    """

    def __init__(self, col2tab, tab2cols):
        self.col2tab = col2tab
        self.tab2cols = tab2cols
        self.release = set(tab2cols) | set(NEW_TABLES)
        self.new = set()
        self._all = None     # release | new, remade when new grows
        self._nnew = -1

    def split(self, cols):
        """{col: table} for the listed columns, and the unlisted ones."""
        placed = {}
        rest = []
        for col in cols:
            table = self.col2tab.get(col)
            if table:
                placed[col] = table
            else:
                rest.append(col)
        return placed, rest

    def new_table(self, rest):
        """A new table from the shared prefix of a file's unlisted columns
        that begin with no release table name, or None."""
        orphans = [c for c in rest
                   if longest_table(table_col(c), self.release) is None]
        if orphans:
            return shared_prefix_table(orphans)
        return None

    def note_file(self, rest):
        """Make a new table (new_table) from a file's unlisted columns."""
        table = self.new_table(rest)
        if table:
            self.new.add(table)

    def vaguer(self, table, cols):
        """True when table is vaguer than the release table one of cols
        begins with, as the shared prefix of a file mixing families is, e.g.
        mr_y_qc__raw for mr_y_qc__raw__dmri__fm__* and __fmri__fm__*."""
        for col in cols:
            rel = longest_table(table_col(col), self.release)
            if rel is not None and not (table == rel or
                                        table.startswith(rel + '__')):
                return True
        return False

    def blocked(self, table, table_cols):
        """True when a release or new table that table begins with already
        holds columns of table's family, e.g. mr_y_qc__raw__dmri holding
        mr_y_qc__raw__dmri__fm__*; table_cols maps each new table to the
        columns placed in it."""
        for other in self.release | self.new:
            if other == table or not table.startswith(other + '__'):
                continue
            cols = list(self.tab2cols.get(other, [])) + \
                list(table_cols.get(other, []))
            if any(table_col(c).startswith(table + '_') for c in cols):
                return True
        return False

    def place(self, col):
        if self._all is None or self._nnew != len(self.new):
            self._all = self.release | self.new
            self._nnew = len(self.new)
        return longest_table(table_col(col), self._all)


class Tables(object):
    """Rows of each table, keyed on the table's key columns, in memory."""

    def __init__(self):
        self.rows = {}        # table -> {key tuple: {col: value}}
        self.cols = {}        # table -> [col, ...] in first-seen order
        self.conflicts = []   # (table, key, col, kept, other, fname)

    def add(self, table, key, values, fname):
        trows = self.rows.setdefault(table, {})
        tcols = self.cols.setdefault(table, [])
        row = trows.setdefault(key, {})
        for col, val in values.items():
            if col not in row:
                if col not in tcols:
                    tcols.append(col)
                row[col] = val
                continue
            old = row[col]
            if old in EMPTY:
                row[col] = val
            elif val not in EMPTY and val != old:
                self.conflicts.append((table, key, col, old, val, fname))

    def names(self):
        return set(self.rows)

    def assemble(self, table):
        """(rows, present columns, None, conflicts as ((n, i), conflict))."""
        conflicts = [((n, 0), c) for n, c in enumerate(self.conflicts)
                     if c[0] == table]
        return self.rows[table], set(self.cols[table]), None, conflicts

    def close(self):
        pass


class SpillError(Exception):
    pass


def spill_write(path, records, compress):
    """Append a list of records to a spill file, as one frame (its length,
    then the pickled, optionally zlib-compressed list); return the bytes
    written. Raises SpillError."""
    data = pickle.dumps(records, SPILL_PROTOCOL)
    if compress:
        data = zlib.compress(data, 1)
    try:
        with open(path, 'ab') as fid:
            fid.write(SPILL_FRAME.pack(len(data)))
            fid.write(data)
    except (IOError, OSError) as e:
        raise SpillError('spill write failed: {}: {}'.format(path, e))
    return SPILL_FRAME.size + len(data)


def spill_read(path, compress):
    """The records of a spill file, in the order written."""
    if not os.path.exists(path):
        return
    with open(path, 'rb') as fid:
        while True:
            head = fid.read(SPILL_FRAME.size)
            if not head:
                break
            n = SPILL_FRAME.unpack(head)[0] \
                if len(head) == SPILL_FRAME.size else -1
            data = fid.read(n) if n >= 0 else b''
            if n < 0 or len(data) != n:
                raise SpillError('spill file truncated: {}'.format(path))
            if compress:
                data = zlib.decompress(data)
            for rec in pickle.loads(data):
                yield rec


class SpillBuffers(object):
    """Records buffered per file and appended to <dirname>/<name> when a
    file's buffer passes SPILL_TABLE_BYTES or all of them SPILL_TOTAL_BYTES
    (sizes estimated), one file open at a time."""

    def __init__(self, dirname, compress):
        self.dirname = dirname
        self.compress = compress
        self.buf = {}         # name -> [record, ...]
        self.size = {}        # name -> bytes buffered
        self.total = 0
        self.nbytes = 0       # bytes written
        self.nfiles = 0

    def path(self, name):
        return os.path.join(self.dirname, name)

    def append(self, name, record, size):
        buf = self.buf.get(name)
        if buf is None:
            buf = self.buf[name] = []
            self.size[name] = 0
            self.nfiles += 1
        buf.append(record)
        self.size[name] += size
        self.total += size
        if self.size[name] > SPILL_TABLE_BYTES:
            self.flush(name)
        elif self.total > SPILL_TOTAL_BYTES:
            self.flush()

    def flush(self, name=None):
        for n in ([name] if name is not None else list(self.buf)):
            if self.buf.get(n):
                self.nbytes += spill_write(self.path(n), self.buf[n],
                                           self.compress)
                self.total -= self.size[n]
                self.buf[n] = []
                self.size[n] = 0

    def read(self, name):
        self.flush(name)
        return spill_read(self.path(name), self.compress)


class SpillTables(object):
    """Rows of each table, spilled to disk as they are added: per table a
    file of (n, key, fname, column set id, values) records, n the add's
    place in the order of every add, then each table assembled alone, as
    Tables.add would have made it."""

    def __init__(self, dirname, compress):
        self.files = SpillBuffers(dirname, compress)
        self.index = {}       # table -> its file name
        self.colsets = {}     # table -> {column tuple: id}
        self.colset_list = {} # table -> [column tuple, ...]
        self.seq = 0

    def add(self, table, key, values, fname):
        name = self.index.get(table)
        if name is None:
            name = self.index[table] = '{}.pkl'.format(len(self.index))
            self.colsets[table] = {}
            self.colset_list[table] = []
        cols = tuple(values)
        cs = self.colsets[table].get(cols)
        if cs is None:
            cs = self.colsets[table][cols] = len(self.colset_list[table])
            self.colset_list[table].append(cols)
        vals = tuple(values.values())
        # in memory: a str object 49 bytes + its length, a tuple slot 8
        size = 160 + sum(len(v) + 57 for v in vals)
        self.files.append(name, (self.seq, key, fname, cs, vals), size)
        self.seq += 1

    def names(self):
        return set(self.index)

    def assemble(self, table):
        """(rows, present columns, column index, conflicts as ((n, i),
        conflict)): rows {key: [value or None per column]}, replaying
        Tables.add."""
        colidx = {}
        csidx = []
        for cols in self.colset_list[table]:
            for c in cols:
                if c not in colidx:
                    colidx[c] = len(colidx)
            csidx.append([colidx[c] for c in cols])
        ncols = len(colidx)
        names = list(colidx)
        rows = {}
        conflicts = []
        for seq, key, fname, cs, vals in self.files.read(self.index[table]):
            row = rows.get(key)
            if row is None:
                row = rows[key] = [None] * ncols
            for i, (ci, val) in enumerate(zip(csidx[cs], vals)):
                old = row[ci]
                if old is None or old in EMPTY:
                    row[ci] = val
                elif val not in EMPTY and val != old:
                    conflicts.append(((seq, i), (table, key, names[ci], old,
                                                 val, fname)))
        return rows, set(colidx), colidx, conflicts

    def close(self):
        self.files.flush()


class Deferred(object):
    """The unlisted columns' values, (key, {col: value}, fname, candidate
    table), in the order read, in memory."""

    def __init__(self):
        self.items = []

    def add(self, key, values, fname, cand):
        self.items.append((key, values, fname, cand))

    def free_cols(self):
        """The columns of the values with no candidate table."""
        for key, values, fname, cand in self.items:
            if cand is None:
                for col in values:
                    yield col

    def __iter__(self):
        return iter(self.items)


class SpillDeferred(object):
    """Deferred, spilled to <dirname>/deferred.pkl; in memory only the
    distinct columns of the values with no candidate table."""

    NAME = 'deferred.pkl'

    def __init__(self, dirname, compress):
        self.files = SpillBuffers(dirname, compress)
        self.cols = set()

    def add(self, key, values, fname, cand):
        if cand is None:
            self.cols.update(values)
        vals = tuple(values.values())
        size = 160 + sum(len(c) + len(v) + 114 for c, v in values.items())
        self.files.append(self.NAME, (key, fname, cand, tuple(values), vals),
                          size)

    def free_cols(self):
        return iter(self.cols)

    def __iter__(self):
        for key, fname, cand, cols, vals in self.files.read(self.NAME):
            yield key, dict(zip(cols, vals)), fname, cand


# the session reader's state, made in each worker process (init_reader)
_READER = {}


def init_reader(col2tab, tab2cols, left_vcols, worker=True):
    """The router and visit filter of read_session; a worker leaves SIGINT
    to its parent."""
    if worker:
        signal.signal(signal.SIGINT, signal.SIG_IGN)
    _READER['router'] = Router(col2tab, tab2cols)
    _READER['vfilter'] = VisitColFilter(left_vcols)


def read_session(task):
    """List, read and route one session's files (task: (pid, sid, sesdir)),
    with no state shared between sessions; return (events, nlisted, nfiles,
    out), events in the order the serial compile would act on them:
      ('a', table, key, values, fname)     a Tables.add
      ('d', key, values, fname, candidate) a deferred value set
      ('c', table)                         a candidate table
      ('n', table)                         a new table (Router.note_file)
      ('s', table, keys)                   a series or per-reviewer table
      ('k', fname, reason)                 a file skipped
      ('v', fname)                         a file gone when read
      ('e', errmsg)                        an error: the compile stops
    and out, the (VISIT_COLS column, key) pairs left out (VisitColFilter)."""
    pid, sid, sesdir = task
    router = _READER['router']
    vfilter = _READER['vfilter']
    for m in vfilter.out:
        vfilter.out[m] = set()
    events = []
    ev = events.append
    nfiles = 0
    fnames = session_files(sesdir)
    for fname in fnames:
        try:
            header, body = read_tsv(fname)
        except FileNotFoundError:
            # removed after it was listed, e.g. a raw QC rerun's
            #   errors.tsv, which the module removes when all scans pass
            ev(('v', fname))
            continue
        if not header or not body:
            ev(('k', fname, 'empty'))
            continue
        # a _behavioral.tsv carries no ids; they come from its path
        if fname.endswith(BEHAV_SUFFIX) and not set(KEYS) & set(header):
            header = KEYS + header
            body = [[pid, sid] + r for r in body]
        if header[:2] != KEYS:
            ev(('k', fname, 'no participant_id, session_id'))
            continue
        rtable, rkeys, reason = review_table(fname, header)
        if reason:
            ev(('k', fname, reason))
            continue
        nfiles += 1
        rows = [dict(zip(header, r)) for r in body]
        for row in rows:
            if row.get('participant_id') != pid or \
                    row.get('session_id') != sid:
                ev(('e', '{} has {} {}, its path {} {}'.format(
                    fname, row.get('participant_id'),
                    row.get('session_id'), pid, sid)))
                return events, len(fnames), nfiles, []
        cols = [c for c in header if c not in KEYS]
        if rtable:
            ev(('s', rtable, rkeys))
            for row in rows:
                values = dict((c, row[c]) for c in header
                              if c not in rkeys)
                if SERIES_KEY in rkeys:
                    if not vfilter.allows((pid, sid), row_column(
                            row[SERIES_KEY], rtable)):
                        continue
                else:
                    values = vfilter.values((pid, sid), values)
                    if values is None:
                        continue
                ev(('a', rtable, tuple(row[k] for k in rkeys), values,
                    fname))
            continue
        if SERIES_KEY in header:
            stable = series_table(cols)
            ev(('s', stable, KEYS + [SERIES_KEY]))
            for row in rows:
                if not vfilter.allows((pid, sid),
                                      row_column(row[SERIES_KEY], stable)):
                    continue
                values = dict((c, row[c]) for c in cols
                              if c != SERIES_KEY)
                ev(('a', stable, (pid, sid, row[SERIES_KEY]), values, fname))
            continue
        if len(rows) > 1:
            ev(('k', fname, '{} rows and no {} column'.format(
                len(rows), SERIES_KEY)))
            continue
        placed, rest = router.split(cols)
        # a file the release does not list at all may be a table of its
        #   own, named for its shared prefix, e.g.
        #   mr_y_rsfmri__corr__gpnet__trim5 rather than the release's
        #   mr_y_rsfmri__corr__gpnet; decided once every file is read
        if not placed and rest:
            table = shared_prefix_table(rest)
            if table and all(table_col(c).startswith(table + '_')
                             for c in rest) \
                    and not router.vaguer(table, rest):
                ev(('c', table))
                ev(('d', (pid, sid), dict((c, rows[0][c]) for c in rest),
                    fname, table))
                continue
        by_table = {}
        for col, table in placed.items():
            by_table.setdefault(table, {})[col] = rows[0][col]
        for table, values in by_table.items():
            values = vfilter.values((pid, sid), values)
            if values is not None:
                ev(('a', table, (pid, sid), values, fname))
        if rest:
            table = router.new_table(rest)
            if table:
                ev(('n', table))
            ev(('d', (pid, sid), dict((c, rows[0][c]) for c in rest), fname,
                None))
    out = [(m, key) for m, keys in vfilter.out.items() for key in keys]
    return events, len(fnames), nfiles, out


def vmhwm_gb():
    """This process's peak resident memory, GB."""
    try:
        with open('/proc/self/status') as fid:
            for line in fid:
                if line.startswith('VmHWM:'):
                    return float(line.split()[1]) / 1024 ** 2
    except (IOError, OSError):
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0 ** 2


def stall_exit(pool, sessions, timeout):
    """No session finished in timeout minutes: print the sessions waited
    on, kill the workers and exit at once (a worker in an uninterruptible
    NFS read cannot be joined)."""
    print('{}: ERROR: no session finished in {:g} min; waiting on:'.format(
        SCRIPTNAME, timeout), file=sys.stderr)
    for pid, sid, sesdir in sessions:
        print('  {}'.format(sesdir), file=sys.stderr)
    for p in getattr(pool, '_pool', []):
        try:
            os.kill(p.pid, signal.SIGKILL)
        except OSError:
            pass
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(1)


def compile_bids_tabdat(rootdirs, outdir, phenotype_dir,
                        sublist=None, seslist=None, id_events_file=None,
                        series_outdir=None, tables='all', forceflag=False,
                        verbose=True, nprocs=8, spill=True, spill_dir=None,
                        spill_compress=True, spill_min_free=SPILL_MIN_FREE,
                        stall_timeout=30):
    """Compile per-session TSVs into one TSV per table.

    Parameters
    ----------
    rootdirs : list of str
        BIDS derivatives trees, each holding sub-*/ses-*/, e.g. a
        cmig_analysis, cmig_postqc or cmig_rawqc tree.
    outdir : str
        Output directory, created if absent.
    phenotype_dir : str
        Directory of the release's per-table json.
    sublist, seslist : list of str, optional
        Participants and sessions to include; default all.
    id_events_file : str, optional
        id_events release csv; only the visits it lists (participant_id,
        session_id) are compiled; default all. A 0 in its optional smri,
        fmri, dmri or rawqc column (VISIT_COLS) leaves out the visit's
        values of that column (value_column, row_column).
    series_outdir : str, optional
        Output directory of the series and per-reviewer tables, created if
        absent; default outdir.
    tables : str
        'all' (default), 'session' (only the session-level tables) or
        'series' (only the series-level and per-reviewer tables).
    forceflag : bool
        Overwrite an existing <outdir>/<table>.tsv (or
        <series_outdir>/<table>.tsv).
    verbose : bool
        Print progress.
    nprocs : int
        Worker processes reading the sessions; 1 reads them in this process.
    spill : bool
        Spill each table's values to disk while reading, then assemble one
        table at a time; False keeps every table in memory.
    spill_dir : str, optional
        Directory the spill directory is made in; default $SCRATCHROOT.
    spill_compress : bool
        zlib-compress (level 1) the spilled values.
    spill_min_free : float
        GB free in spill_dir needed at the start.
    stall_timeout : float
        Minutes with no session finished before the process exits with
        status 1 (nprocs > 1); 0: no limit.

    Returns
    -------
    written : dict {table: path}
    errcode : int    0=success 1=error
    errmsg : str
    """
    written = {}
    if tables not in TABLE_CHOICES:
        return written, 1, 'tables must be one of {}: {}'.format(
            ', '.join(TABLE_CHOICES), tables)
    # the kind of table requested (tables below is the compiled Tables)
    kind = tables
    if isinstance(rootdirs, str):
        rootdirs = [rootdirs]
    for rootdir in rootdirs:
        if not os.path.isdir(rootdir):
            return written, 1, 'rootdir not found: {}'.format(rootdir)
    if not os.path.isdir(phenotype_dir):
        return written, 1, 'phenotype_dir not found: {}'.format(phenotype_dir)
    nprocs = int(nprocs)
    if nprocs < 1:
        return written, 1, 'nprocs must be at least 1: {}'.format(nprocs)
    if spill:
        spill_dir = spill_dir or os.environ.get('SCRATCHROOT')
        if not spill_dir:
            return written, 1, 'no spill_dir given and SCRATCHROOT not set'
        if not os.path.isdir(spill_dir):
            return written, 1, 'spill_dir not found: {}'.format(spill_dir)
        st = os.statvfs(spill_dir)
        free = st.f_bavail * st.f_frsize / 1024.0 ** 3
        if free < spill_min_free:
            return written, 1, 'spill_dir {} has {:.1f} GB free, under ' \
                'spill_min_free {:g} GB'.format(spill_dir, free,
                                                spill_min_free)
    col2tab, tab2cols = load_release_tables(phenotype_dir)
    if not tab2cols:
        return written, 1, 'no {}*.json in {}'.format(TABLE_PREFIX,
                                                       phenotype_dir)
    visits = None
    left_out = []      # (pid, sid, rootdir) of the visits not in id_events_file
    left_vcols = {}    # column -> visits with a 0 in that id_events column
    if id_events_file:
        if not os.path.isfile(id_events_file):
            return written, 1, 'id_events_file not found: {}'.format(
                id_events_file)
        try:
            visits, left_vcols = read_id_events(id_events_file)
        except ValueError as e:
            return written, 1, str(e)
        _msg(verbose, '{} visits in {}'.format(len(visits), id_events_file))
        for vcol in VISIT_COLS:
            if vcol in left_vcols:
                _msg(verbose, '{} visits with {} 0, their {} values left '
                     'out'.format(len(left_vcols[vcol]), vcol, vcol))
    tmpdir = None
    pool = None
    try:
        # the workers, forked before any large state
        if nprocs > 1:
            pool = multiprocessing.get_context('fork').Pool(
                nprocs, init_reader, (col2tab, tab2cols, left_vcols))
        else:
            init_reader(col2tab, tab2cols, left_vcols, worker=False)
        if spill:
            tmpdir = tempfile.mkdtemp(prefix='compile_tabdat_', dir=spill_dir)
            _msg(verbose, 'spill dir {}'.format(tmpdir))
            tables = SpillTables(tmpdir, spill_compress)
            deferred = SpillDeferred(tmpdir, spill_compress)
        else:
            tables = Tables()
            deferred = Deferred()
        return _compile(rootdirs, outdir, col2tab, tab2cols, sublist, seslist,
                        id_events_file, visits, left_out, left_vcols,
                        series_outdir, kind, forceflag, verbose, nprocs, pool,
                        tables, deferred, stall_timeout, tmpdir)
    except SpillError as e:
        return written, 1, str(e)
    finally:
        if pool is not None:
            pool.terminate()
            pool.join()
        if tmpdir:
            shutil.rmtree(tmpdir, ignore_errors=True)


def _compile(rootdirs, outdir, col2tab, tab2cols, sublist, seslist,
             id_events_file, visits, left_out, left_vcols, series_outdir,
             kind, forceflag, verbose, nprocs, pool, tables, deferred,
             stall_timeout, tmpdir):
    """compile_bids_tabdat's reading, placement and writing."""
    written = {}
    vfilter = VisitColFilter(left_vcols)
    router = Router(col2tab, tab2cols)
    candidates = set() # tables of their own, files no json lists
    unplaced = {}      # col -> first file
    skipped = []       # (fname, reason)
    vanished = []      # files listed but gone when read
    series_tables = {} # series and per-reviewer tables -> key columns
    nfiles = 0

    # the sessions of every root, read in this order
    tasks = []
    root_end = {}      # index of a root's last session -> rootdir
    for rootdir in rootdirs:
        sessions = find_sessions(rootdir, sublist, seslist, visits, left_out)
        _msg(verbose, '{} sessions under {}'.format(len(sessions), rootdir))
        tasks += sessions
        if sessions:
            root_end[len(tasks) - 1] = rootdir
    t0 = time.time()
    if pool is not None:
        timeout = stall_timeout * 60 if stall_timeout and stall_timeout > 0 \
            else None
        # at most READ_AHEAD sessions a worker submitted and not yet taken,
        #   so results do not pile up when this process falls behind
        pending = collections.deque()
        nsub = 0
        while nsub < len(tasks) and nsub < READ_AHEAD * nprocs:
            pending.append(pool.apply_async(read_session, (tasks[nsub],)))
            nsub += 1
    nlisted = 0
    rlisted = rses = 0
    for i in range(len(tasks)):
        if pool is not None:
            try:
                res = pending.popleft().get(timeout)
            except multiprocessing.TimeoutError:
                if tmpdir:
                    shutil.rmtree(tmpdir, ignore_errors=True)
                stall_exit(pool, tasks[i:i + nprocs], stall_timeout)
            if nsub < len(tasks):
                pending.append(pool.apply_async(read_session,
                                                (tasks[nsub],)))
                nsub += 1
        else:
            res = read_session(tasks[i])
        events, n_listed, n_files, out = res
        nlisted += n_listed
        nfiles += n_files
        rlisted += n_listed
        rses += 1
        for m, key in out:
            vfilter.out[m].add(key)
        for e in events:
            t = e[0]
            if t == 'a':
                tables.add(e[1], e[2], e[3], e[4])
            elif t == 'd':
                deferred.add(e[1], e[2], e[3], e[4])
            elif t == 'c':
                candidates.add(e[1])
            elif t == 'n':
                router.new.add(e[1])
            elif t == 's':
                series_tables[e[1]] = e[2]
            elif t == 'k':
                skipped.append((e[1], e[2]))
            elif t == 'v':
                vanished.append(e[1])
                print('{}: WARNING: {} no longer exists, skipped'.format(
                    SCRIPTNAME, e[1]))
            elif t == 'e':
                return written, 1, e[1]
        if (i + 1) % PROGRESS_EVERY == 0 or i in root_end:
            _msg(verbose, '{}{} of {} sessions, {} tsv files listed, {} read, '
                 '{:.1f} min, VmHWM {:.2f} GB'.format(
                     '{}: {} sessions, {} tsv files listed; '.format(
                         root_end[i], rses, rlisted) if i in root_end else '',
                     i + 1, len(tasks), nlisted, nfiles,
                     (time.time() - t0) / 60.0, vmhwm_gb()))
            if i in root_end:
                rlisted = rses = 0
    if pool is not None:
        pool.close()
        pool.join()
        _msg(verbose, 'reader processes: max RSS {:.2f} GB'.format(
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss /
            1024.0 ** 2))

    # a candidate is a table of its own unless a table it begins with already
    #   holds columns of its family, placed from the other files
    table_cols = {}
    for col in deferred.free_cols():
        t = router.place(col)
        if t is not None:
            table_cols.setdefault(t, set()).add(col)
    own = set(t for t in candidates if not router.blocked(t, table_cols))
    router.new |= own

    # the unlisted columns, now that every new table is known
    placement = {}
    for key, values, fname, cand in deferred:
        by_table = {}
        for col, val in values.items():
            if col not in placement:
                placement[col] = cand if cand in own else router.place(col)
            table = placement[col]
            if table is None:
                unplaced.setdefault(col, fname)
                continue
            by_table.setdefault(table, {})[col] = val
        for table, values in by_table.items():
            values = vfilter.values(key, values)
            if values is not None:
                tables.add(table, key, values, fname)
    tables.close()

    if visits is not None:
        _msg(verbose, '{} visits not in {}, left out'.format(
            len(left_out), id_events_file))
    for vcol in VISIT_COLS:
        if vcol in vfilter.out:
            _msg(verbose, '{} visits with {} values left out'.format(
                len(vfilter.out[vcol]), vcol))
    names = tables.names()
    _msg(verbose, '{} files read, {} tables'.format(nfiles, len(names)))
    if tmpdir:
        _msg(verbose, 'spill: {:.2f} GB in {} files, {:.1f} min'.format(
            (tables.files.nbytes + deferred.files.nbytes) / 1024.0 ** 3,
            tables.files.nfiles + deferred.files.nfiles,
            (time.time() - t0) / 60.0))
    if vanished:
        print('{}: WARNING: {} files gone when read, skipped'.format(
            SCRIPTNAME, len(vanished)))
    if not series_outdir:
        series_outdir = outdir
    # the tables requested, of the kind tables names
    wanted = sorted(t for t in names
                    if kind in ('all', 'series' if t in series_tables
                                else 'session'))
    os.makedirs(outdir, exist_ok=True)
    if any(t in series_tables for t in wanted):
        os.makedirs(series_outdir, exist_ok=True)
    report = []
    conflicts = []
    for table in wanted:
        trows, present, colidx, tconf = tables.assemble(table)
        conflicts += tconf
        tdir = series_outdir if table in series_tables else outdir
        path = os.path.join(tdir, table + '.tsv')
        keys = series_tables.get(table, KEYS)
        release = tab2cols.get(table, [])
        cols = [c for c in release if c in present]
        new = sorted(c for c in present if c not in set(release))
        missing = [c for c in release if c not in present]
        report.append((table, len(trows), len(cols), len(release),
                       missing, new))
        if os.path.exists(path) and not forceflag:
            _msg(verbose, '{} exists, skipping (forceflag=False)'.format(path))
            continue
        with open(path, 'w') as fid:
            writer = csv.writer(fid, delimiter='\t', lineterminator='\n')
            writer.writerow(keys + cols + new)
            # n/a for a column the row lacks or an empty value, since a
            #   BIDS tsv cell is never empty
            if colidx is None:
                for key in sorted(trows):
                    row = trows[key]
                    writer.writerow(list(key) +
                                    [row.get(c) or NA for c in cols + new])
            else:
                idx = [colidx[c] for c in cols + new]
                for key in sorted(trows):
                    row = trows[key]
                    writer.writerow(list(key) + [row[j] or NA for j in idx])
        written[table] = path
        trows = None
    if tmpdir:
        _msg(verbose, 'tables assembled and written, {:.1f} min, VmHWM '
             '{:.2f} GB'.format((time.time() - t0) / 60.0, vmhwm_gb()))

    # the conflicts and unplaced (session-level) columns of the tables
    #   requested, in the order of the adds
    conflicts = [c for _, c in sorted(conflicts, key=lambda x: x[0])]
    if kind == 'series':
        unplaced = {}
    write_report(os.path.join(outdir, REPORT_NAME), rootdirs, nfiles, report,
                 unplaced, skipped, conflicts, id_events_file,
                 left_out, series_outdir if series_outdir != outdir else None,
                 kind, vanished, left_vcols)
    _msg(verbose, 'wrote {} tables and {}'.format(len(written), REPORT_NAME))
    errcode = 0
    errmsg = ''
    if conflicts:
        errcode = 1
        errmsg = '{} conflicting values; see {}'.format(
            len(conflicts), REPORT_NAME)
    return written, errcode, errmsg


def write_report(path, rootdirs, nfiles, report, unplaced, skipped,
                 conflicts, id_events_file=None, left_out=None,
                 series_outdir=None, kind='all', vanished=None,
                 left_vcols=None):
    with open(path, 'w') as fid:
        fid.write('{} report\n'.format(SCRIPTNAME))
        for rootdir in rootdirs:
            fid.write('  root {}\n'.format(rootdir))
        vcols = [m for m in VISIT_COLS if m in (left_vcols or {})]
        if id_events_file:
            fid.write('  id_events {}\n'.format(id_events_file))
        if vcols:
            fid.write('  id_events 0/1 columns {}: a 0 leaves out the '
                      'visit\'s values of that column\n'.format(
                          ', '.join(vcols)))
            fid.write('  the inclusion flags (cmig_set_imgincl_abcd.py) that '
                      'need the values left out are 0 for those visits\n')
        fid.write('  tables {}\n'.format(
            {'all': 'all (session, series and per-reviewer)',
             'session': 'session (session-level only)',
             'series': 'series (series-level and per-reviewer only)'}[kind]))
        if series_outdir and kind != 'session':
            fid.write('  series tables in {}\n'.format(series_outdir))
        fid.write('  {} files, {} tables\n'.format(nfiles, len(report)))
        fid.write('  {} files gone when read\n\n'.format(len(vanished or [])))
        fid.write('{:<60s} {:>6s} {:>9s} {:>8s} {:>5s}\n'.format(
            'table', 'rows', 'release', 'missing', 'new'))
        for table, nrows, npresent, nrelease, missing, new in report:
            fid.write('{:<60s} {:>6d} {:>4d}/{:<4d} {:>8d} {:>5d}\n'.format(
                table, nrows, npresent, nrelease, len(missing), len(new)))
        fid.write('\nMISSING RELEASE COLUMNS, per table\n')
        for table, _, _, _, missing, _ in report:
            for col in missing:
                fid.write('  {}\t{}\n'.format(table, col))
        fid.write('\nNEW COLUMNS, per table\n')
        for table, _, _, _, _, new in report:
            for col in new:
                fid.write('  {}\t{}\n'.format(table, col))
        fid.write('\nCOLUMNS NO RULE PLACED ({})\n'.format(len(unplaced)))
        for col in sorted(unplaced):
            fid.write('  {}\t{}\n'.format(col, os.path.basename(unplaced[col])))
        fid.write('\nFILES SKIPPED ({})\n'.format(len(skipped)))
        for fname, reason in skipped:
            fid.write('  {}\t{}\n'.format(fname, reason))
        fid.write('\nFILES GONE WHEN READ, SKIPPED ({})\n'.format(
            len(vanished or [])))
        for fname in vanished or []:
            fid.write('  {}\n'.format(fname))
        fid.write('\nCONFLICTING VALUES ({})\n'.format(len(conflicts)))
        for table, key, col, old, val, fname in conflicts:
            fid.write('  {}\t{}\t{}\tkept {}\tother {}\t{}\n'.format(
                table, ' '.join(key), col, old, val, os.path.basename(fname)))
        if id_events_file:
            fid.write('\nVISITS NOT IN THE ID_EVENTS FILE, LEFT OUT ({})\n'.format(
                len(left_out)))
            for pid, sid, rootdir in sorted(left_out):
                fid.write('  {}\t{}\t{}\n'.format(pid, sid, rootdir))
        if vcols:
            out = sorted((pid, sid, m) for m in vcols
                         for pid, sid in left_vcols[m])
            fid.write('\nVISITS WITH VALUES LEFT OUT, AN ID_EVENTS 0/1 '
                      'COLUMN 0 ({})\n'.format(len(out)))
            for pid, sid, m in out:
                fid.write('  {}\t{}\t{}\n'.format(pid, sid, m))


def build_parser():
    parser = argparse.ArgumentParser(
        description='Compile the per-session TSVs under BIDS derivatives '
                    'trees into one TSV per table, in the release layout.')
    parser.add_argument('rootdirs', nargs='+',
                        help='BIDS derivatives trees holding sub-*/ses-*/')
    parser.add_argument('--outdir', required=True,
                        help='Output directory')
    parser.add_argument('--phenotype_dir', required=True,
                        help='Release per-table json directory '
                             '(rawdata/phenotype of the release)')
    parser.add_argument('--sublist', nargs='+', default=None,
                        help='Participants to include (default: all)')
    parser.add_argument('--seslist', nargs='+', default=None,
                        help='Sessions to include (default: all)')
    parser.add_argument('--id_events_file', default=None,
                        help='id_events release csv; only the visits it lists '
                             '(participant_id, session_id) are compiled '
                             '(default: all); a 0 in its optional smri, '
                             'fmri, dmri or rawqc column leaves out the '
                             'visit\'s values of that column (rawqc: the '
                             'mr_y_qc__raw__* tables; a missing column: '
                             'included)')
    parser.add_argument('--series_outdir', default=None,
                        help='Output directory of the series-level tables, '
                             '<...>__series, and the manual QC per-reviewer '
                             'tables, <...>__review (default: --outdir)')
    parser.add_argument('--tables', default='all', choices=TABLE_CHOICES,
                        help='Tables to write: session, the session-level '
                             'tables (into --outdir); series, the '
                             'series-level and per-reviewer tables (into '
                             '--series_outdir); all, both (default: all)')
    parser.add_argument('--forceflag', type=int, default=0, choices=[0, 1],
                        help='Overwrite existing tables (default: 0)')
    parser.add_argument('--verbose', type=int, default=1, choices=[0, 1],
                        help='Display status messages (default: 1)')
    parser.add_argument('--nprocs', type=int, default=8,
                        help='Worker processes reading the sessions; 1 reads '
                             'them in the main process (default: 8)')
    parser.add_argument('--spill', type=int, default=1, choices=[0, 1],
                        help='Spill each table\'s values to disk while '
                             'reading, then assemble one table at a time; 0 '
                             'keeps every table in memory (default: 1)')
    parser.add_argument('--spill_dir', default=None,
                        help='Directory the spill directory is made in, and '
                             'removed from at the end (default: '
                             '$SCRATCHROOT; with neither, an error)')
    parser.add_argument('--spill_compress', type=int, default=1,
                        choices=[0, 1],
                        help='zlib-compress the spilled values (default: 1)')
    parser.add_argument('--spill_min_free', type=float,
                        default=SPILL_MIN_FREE,
                        help='GB free in --spill_dir needed at the start '
                             '(default: {})'.format(SPILL_MIN_FREE))
    parser.add_argument('--stall_timeout', type=float, default=30,
                        help='Minutes with no session read before the '
                             'compile stops with exit status 1, with --nprocs '
                             'over 1; 0: no limit (default: 30)')
    return parser


def parse_args():
    return build_parser().parse_args()


def run(args):
    written, errcode, errmsg = compile_bids_tabdat(
        args.rootdirs, args.outdir, phenotype_dir=args.phenotype_dir,
        sublist=args.sublist, seslist=args.seslist,
        id_events_file=args.id_events_file,
        series_outdir=args.series_outdir, tables=args.tables,
        forceflag=bool(args.forceflag),
        verbose=bool(args.verbose), nprocs=args.nprocs,
        spill=bool(args.spill), spill_dir=args.spill_dir,
        spill_compress=bool(args.spill_compress),
        spill_min_free=args.spill_min_free,
        stall_timeout=args.stall_timeout)
    if errcode:
        print('{}: ERROR: {}'.format(SCRIPTNAME, errmsg), file=sys.stderr)
    return errcode, errmsg


def main():
    errcode, _ = run(parse_args())
    sys.exit(errcode)


if __name__ == '__main__':
    main()
