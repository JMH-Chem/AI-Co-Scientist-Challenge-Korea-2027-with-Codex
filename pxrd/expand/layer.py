"""Expose one immutable public catalogue plus a separate SQLite suffix."""

import os
import sqlite3
from contextlib import closing
from pathlib import Path

BASE_FILE = "expanded.base.db"
SUFFIX_ID = 0x50585244


def uri(path):
    return path.absolute().as_uri() + "?mode=ro&immutable=1"


def layered(db):
    return db.execute("pragma main.application_id").fetchone()[0] == SUFFIX_ID


def require_flat(folder):
    with closing(sqlite3.connect(uri(folder / "expanded.db"), uri=True)) as db:
        if layered(db) or os.path.lexists(folder / BASE_FILE):
            raise ValueError("cannot use a layered catalogue as an append base")


def attach(db, path):
    """Keep both indexes usable for ID and formula lookups through the union."""
    if not path.is_file():
        raise ValueError("missing immutable SQLite prefix")
    db.execute("attach database ? as prefix", (uri(path),))
    if db.execute("pragma prefix.application_id").fetchone()[0] == SUFFIX_ID:
        raise ValueError("nested SQLite prefix")
    for table in ("systems", "aliases"):
        db.execute(
            f"create temp view {table} as select * from prefix.{table} "
            f"union all select * from main.{table}"
        )


def create_suffix(folder, base):
    prefix = folder / BASE_FILE
    prefix.symlink_to(os.path.relpath((base / "expanded.db").resolve(), folder.resolve()))
    db = sqlite3.connect(folder / "expanded.db", uri=True)
    try:
        db.executescript(f"""
            pragma application_id={SUFFIX_ID};
            create table systems(id integer primary key, source text, label text,
                                 numbers blob, positions blob, cell blob, formula blob);
            create table aliases(id integer, source text, label text);
            create index by_formula on systems(formula);
        """)
        attach(db, prefix)
        return db
    except BaseException:
        db.close()
        raise


def open_bank(folder=Path(".")):
    db = sqlite3.connect(uri(folder / "expanded.db"), uri=True)
    try:
        prefix = folder / BASE_FILE
        if layered(db):
            attach(db, prefix)
        elif os.path.lexists(prefix):
            raise ValueError("unexpected prefix for an unmarked SQLite catalogue")
        return db
    except BaseException:
        db.close()
        raise
