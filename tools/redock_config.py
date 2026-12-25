# -*- coding: utf-8 -*-
"""Configuration loading and validation for YAML-driven redocking."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

try:
    import yaml
except ImportError as exc:
    raise SystemExit(
        "缺少 PyYAML，请执行：python -m pip install pyyaml"
    ) from exc


@dataclass
class LigandSelection:
    chains: list[str]
    resnames: set[str]
    resseq_ranges: list[tuple[int, int]] = field(default_factory=list)
    exclude_resnames: set[str] = field(default_factory=set)

    def matches(self, chain: str, resname: str, resseq: int) -> bool:
        if self.chains and chain not in self.chains:
            return False
        if self.resnames and resname not in self.resnames:
            return False
        if resname in self.exclude_resnames:
            return False
        if self.resseq_ranges:
            return any(lo <= resseq <= hi for lo, hi in self.resseq_ranges)
        return True


@dataclass
class TargetConfig:
    raw: dict[str, Any]
    target_id: str
    pdb_path: Path
    mode: str
    ligand_selection: LigandSelection
    receptor_chain_rule: str
    receptor_chain: str | None
    contact_cutoff: float
    site_name: str | None
    site_residues: list[int]
    numbering_offset: int
    docking: dict[str, Any]
    note: str = ""
    parent_target_id: str | None = None

    @property
    def ligand_chains(self) -> list[str]:
        return self.ligand_selection.chains


def _target_matches(
    target_id: str,
    parent_target_id: str | None,
    only: set[str] | None,
) -> bool:
    if not only:
        return True

    target_id = target_id.upper()
    parent = (parent_target_id or "").upper()

    for item in only:
        item = item.upper()
        if target_id == item or parent == item:
            return True
        # ?????????????????? 6K2N ?? 6K2N-G/H
        if target_id.startswith(item + "-"):
            return True

    return False


def _as_list(value: Any, name: str) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


def _as_int_range(item: Any) -> tuple[int, int]:
    if isinstance(item, (list, tuple)) and len(item) == 2:
        return int(item[0]), int(item[1])
    raise ValueError(f"resseq_ranges 项必须是 [start, end]，实际为 {item!r}")


def load_config(path: str | Path) -> dict[str, Any]:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"配置文件不存在：{path}")
    with path.open("r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict):
        raise ValueError(f"配置文件顶层必须是 mapping：{path}")
    if not data.get("targets"):
        raise ValueError(f"配置文件缺少 targets：{path}")
    return data


def resolve_targets(
    config: dict[str, Any],
    config_path: str | Path,
    only: set[str] | None = None,
) -> list[TargetConfig]:
    config_file = Path(config_path).resolve()
    config_root = config_file.parent
    project_root = config_root.parent.parent
    defaults = config.get("defaults", {}) or {}

    pdb_dir = Path(str(defaults.get("pdb_dir", "config/ref/ref_pdb")))
    if not pdb_dir.is_absolute():
        pdb_dir = project_root / pdb_dir

    targets: list[TargetConfig] = []
    seen: set[str] = set()

    for raw in config["targets"]:
        if not isinstance(raw, dict):
            raise ValueError(f"targets ???? mapping ??{raw!r}")

        parent_id = str(raw.get("id") or raw.get("pdb") or "").strip()
        if not parent_id:
            raise ValueError(f"???? id/pdb ? target?{raw!r}")

        # ????????????
        # ?? ID?? 6K2N-H????????????
        if only and not any(
            item.upper() == parent_id.upper()
            or item.upper().startswith(parent_id.upper() + "-")
            for item in only
        ):
            continue

        if parent_id in seen:
            raise ValueError(f"target id ???{parent_id}")
        seen.add(parent_id)

        pdb_name = str(raw.get("pdb") or f"VP8_ref_{parent_id}.pdb")
        pdb_path = pdb_dir / pdb_name
        if not pdb_path.exists():
            raise FileNotFoundError(f"[{parent_id}] PDB ????{pdb_path}")

        ligand_raw = raw.get("ligand_selection", {}) or {}
        chains = [
            str(x).strip()
            for x in _as_list(ligand_raw.get("chains"), "ligand_selection.chains")
            if str(x).strip()
        ]
        if not chains:
            raise ValueError(f"[{parent_id}] ligand_selection.chains ????")

        resnames = {
            str(x).strip().upper()
            for x in _as_list(
                ligand_raw.get("resnames") or defaults.get("ligand_resnames"),
                "ligand_selection.resnames",
            )
            if str(x).strip()
        }
        if not resnames:
            raise ValueError(f"[{parent_id}] ligand_selection.resnames ????")

        exclude = {
            str(x).strip().upper()
            for x in _as_list(
                ligand_raw.get("exclude_resnames") or defaults.get("exclude_resnames"),
                "exclude_resnames",
            )
            if str(x).strip()
        }

        ranges = [
            _as_int_range(x)
            for x in _as_list(ligand_raw.get("resseq_ranges"), "resseq_ranges")
        ]

        receptor_raw = raw.get("receptor", {}) or {}
        receptor_rule = str(
            receptor_raw.get("chain_rule")
            or defaults.get("protein_chain_rule")
            or "glycan_contacting"
        )
        receptor_chain = receptor_raw.get("chain")
        if receptor_rule == "explicit" and not receptor_chain:
            raise ValueError(
                f"[{parent_id}] receptor.chain_rule=explicit ????? receptor.chain"
            )

        site_raw = raw.get("site", {}) or {}
        site_residues = [
            int(x) for x in _as_list(site_raw.get("residues"), "site.residues")
        ]
        numbering_offset = int(site_raw.get("numbering_offset", 0))

        docking = {
            **{
                k: v
                for k, v in defaults.items()
                if k not in {
                    "pdb_dir",
                    "protein_chain_rule",
                    "ligand_chain_rule",
                    "ligand_resnames",
                    "exclude_resnames",
                }
            },
            **(raw.get("docking", {}) or {}),
        }

        mode = str(raw.get("mode") or config.get("mode") or "self_dock")
        if mode not in {"self_dock", "predict"}:
            raise ValueError(
                f"[{parent_id}] mode ??? self_dock ? predict???? {mode}"
            )

        if mode == "self_dock" and not site_residues:
            raise ValueError(f"[{parent_id}] self_dock ?????? site.residues")

        # ????????????????
        # ?? 6K2N + [G, H] -> 6K2N-G?6K2N-H?
        expand_chains = bool(raw.get("expand_ligand_chains", True))
        chain_items = chains if expand_chains and len(chains) > 1 else [None]

        for chain in chain_items:
            instance_id = f"{parent_id}-{chain}" if chain else parent_id
            instance_chains = [chain] if chain else chains

            if only and not _target_matches(
                instance_id,
                parent_id if chain else None,
                only,
            ):
                continue

            targets.append(
                TargetConfig(
                    raw=raw,
                    target_id=instance_id,
                    pdb_path=pdb_path,
                    mode=mode,
                    ligand_selection=LigandSelection(
                        chains=instance_chains,
                        resnames=resnames,
                        resseq_ranges=ranges,
                        exclude_resnames=exclude,
                    ),
                    receptor_chain_rule=receptor_rule,
                    receptor_chain=str(receptor_chain) if receptor_chain else None,
                    contact_cutoff=float(
                        receptor_raw.get("contact_cutoff")
                        or defaults.get("contact_cutoff", 4.5)
                    ),
                    site_name=site_raw.get("name"),
                    site_residues=site_residues,
                    numbering_offset=numbering_offset,
                    docking=docking,
                    note=str(raw.get("note", "")),
                    parent_target_id=parent_id if chain else None,
                )
            )

    if only:
        only_upper = {str(item).upper() for item in only}
        available = {t.target_id.upper() for t in targets}
        available_parents = {
            (t.parent_target_id or t.target_id).upper() for t in targets
        }
        missing = {
            item
            for item in only_upper
            if item not in available
            and item not in available_parents
            and not any(
                tid.startswith(item + "-")
                for tid in available
            )
        }
        if missing:
            raise SystemExit(f"?????? target?{sorted(missing)}")

    return targets
