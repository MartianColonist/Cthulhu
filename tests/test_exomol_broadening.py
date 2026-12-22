#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Offline tests for ExoMol broadening file conversion and reading."""

import numpy as np

from Cthulhu import ExoMol, broadening


def test_process_files_reads_a0_records(tmp_path, monkeypatch):
    input_dir = tmp_path / 'in'
    input_dir.mkdir()
    (input_dir / 'air.broad').write_text('a0 0.0500 0.700 0\n' 'a0 0.0400 0.700 1\n')
    run_dir = tmp_path / 'run'
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)

    ExoMol.process_files(str(input_dir) + '/')

    assert [f.name for f in input_dir.iterdir()] == ['air.broad']
    J_max, J_broad_all, gamma_0_air, n_L_air = broadening.read_air(str(input_dir) + '/')
    assert broadening.det_broad(str(input_dir) + '/') == 'air'
    assert J_max == 1.0
    assert list(J_broad_all) == [0.0, 1.0]
    assert list(gamma_0_air) == [0.05, 0.04]
    assert list(n_L_air) == [0.7, 0.7]


def test_process_files_reads_m0_records(tmp_path, monkeypatch):
    # CO2 from ExoMol publishes its air broadening file with the m0 recipe only.
    input_dir = tmp_path / 'in'
    input_dir.mkdir()
    (input_dir / 'air.broad').write_text('m0        0.0949     0.6900      1\n'
                                         'm0        0.0903     0.6900      2\n'
                                         'm0        0.0880     0.7000      3\n')
    run_dir = tmp_path / 'run'
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)

    ExoMol.process_files(str(input_dir) + '/')

    assert broadening.det_broad(str(input_dir) + '/') == 'air'
    J_max, J_broad_all, gamma_0_air, n_L_air = broadening.read_air(str(input_dir) + '/')
    assert J_max == 3.0
    assert list(J_broad_all) == [1.0, 2.0, 3.0]
    assert gamma_0_air[0] == 0.0949
    assert gamma_0_air[2] == 0.0880
    assert n_L_air[2] == 0.7


def test_process_files_m0_uses_abs_m_and_averages_duplicates(tmp_path, monkeypatch):
    input_dir = tmp_path / 'in'
    input_dir.mkdir()
    (input_dir / 'air.broad').write_text('m0      0.0800      0.760      -1\n'
                                         'm0      0.0700      0.700       1\n'
                                         'm0      0.0600      0.650       2\n')
    run_dir = tmp_path / 'run'
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)

    ExoMol.process_files(str(input_dir) + '/')

    _, J_broad_all, gamma_0_air, n_L_air = broadening.read_air(str(input_dir) + '/')
    assert list(J_broad_all) == [1.0, 2.0]
    assert np.isclose(gamma_0_air[0], 0.0750)
    assert np.isclose(n_L_air[0], 0.73)
    assert gamma_0_air[1] == 0.06


def test_process_files_prefers_a0_over_m0(tmp_path, monkeypatch):
    input_dir = tmp_path / 'in'
    input_dir.mkdir()
    (input_dir / 'air.broad').write_text('a0        0.1250    0.77     0\n'
                                         'a0        0.1236    0.77     1\n'
                                         'm0        0.1270     0.7700      1\n'
                                         'm0        0.1230     0.7600      2\n')
    run_dir = tmp_path / 'run'
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)

    ExoMol.process_files(str(input_dir) + '/')

    _, J_broad_all, gamma_0_air, _ = broadening.read_air(str(input_dir) + '/')
    assert list(J_broad_all) == [0.0, 1.0]
    assert list(gamma_0_air) == [0.125, 0.1236]


def test_process_files_skips_unsupported_records(tmp_path, monkeypatch):
    # a5 records carry extra quantum numbers that Cthulhu cannot use.
    input_dir = tmp_path / 'in'
    input_dir.mkdir()
    (input_dir / 'air.broad').write_text('a5      0.1045      0.750       1       1       1       0       0       0\n'
                                         'a5      0.1064      0.750       1       0       1       0       0       0\n')
    run_dir = tmp_path / 'run'
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)

    ExoMol.process_files(str(input_dir) + '/')

    # The raw file is removed instead of leaving a header-only air.broad behind,
    # so det_broad falls back to Sharp & Burrows broadening without an EmptyDataError.
    assert list(input_dir.iterdir()) == []
    assert broadening.det_broad(str(input_dir) + '/') == 'SB07'
    J_max, J_broad_all, gamma_0_SB07 = broadening.read_SB07(str(input_dir) + '/')
    assert J_max == 30.0
    assert len(gamma_0_SB07) == 31
