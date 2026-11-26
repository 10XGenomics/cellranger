# Copyright (c) 2018 10X Genomics, Inc. All rights reserved.
#
"""The Python version of the SampleDef passed around inside the pipeline.

Any code related to the argshim doesn't belong here.
"""

from __future__ import annotations

from enum import Enum


class FastqMode(Enum):
    """FastqMode enum mirroring lib/rust/cr_types/src/sample_def.rs."""

    BCL_PROCESSOR = "BCL_PROCESSOR"
    ILMN_BCL2FASTQ = "ILMN_BCL2FASTQ"
    ONT = "ONT"
    PACBIO = "PACBIO"
    SBX = "SBX"


PLATFORM_ILMN = "ilmn"
PLATFORM_ONT = "ont"
PLATFORM_PACBIO = "pb"
PLATFORM_SBX = "sbx"
PLATFORM_ULTIMA = "ult"

_FASTQ_MODE_PLATFORM = {
    FastqMode.BCL_PROCESSOR: PLATFORM_ILMN,
    FastqMode.ILMN_BCL2FASTQ: PLATFORM_ILMN,
    FastqMode.ONT: PLATFORM_ONT,
    FastqMode.PACBIO: PLATFORM_PACBIO,
    FastqMode.SBX: PLATFORM_SBX,
}


def platform_for_fastq_mode(fastq_mode: FastqMode) -> str:
    """Return the declared sequencing platform that produces FASTQs in this mode.

    Mirrors FastqMode::platform in lib/rust/cr_types/src/sample_def.rs.
    """
    return _FASTQ_MODE_PLATFORM[fastq_mode]


def display_q30_scores(declared: str | None, inferred: str | None) -> bool:
    """Whether Q30 base-quality metrics are meaningful and should be shown for a library.

    Mirrors `SequencingPlatform::display_q30_scores` in lib/rust/cr_types/src/types.rs.
    """
    if declared == PLATFORM_SBX:
        return False
    if declared in (PLATFORM_ONT, PLATFORM_PACBIO, PLATFORM_ULTIMA):
        return True
    if declared == PLATFORM_ILMN:
        return inferred == PLATFORM_ILMN
    return True


class SampleDef:
    """Sample definitions."""

    def __init__(  # noqa: ANN204, PLR0913, PLR0917
        self,
        fastq_mode: FastqMode,
        read_path: str,
        gem_group: int | None = None,
        lanes: list[int] | None = None,
        library_type: str | None = None,
        r1_length: int | None = None,
        r2_length: int | None = None,
        sample_indices: list[str] | None = None,
        sample_names: list[str] | None = None,
        subsample_rate: float | None = None,
        fastq_id: str | None = None,
        declared_platform: str | None = None,
    ):
        self.fastq_mode = fastq_mode
        self.gem_group = gem_group
        self.lanes = lanes
        self.library_type = library_type
        self.r1_length = r1_length
        self.r2_length = r2_length
        self.sample_indices = sample_indices
        self.sample_names = sample_names
        self.subsample_rate = subsample_rate
        self.fastq_id = fastq_id
        self.declared_platform = declared_platform
        self.read_path = read_path

    def to_dict(self) -> dict:
        """Convert the BaseSampleDef instance to a dictionary with fastq_mode as a string."""
        return {
            "fastq_mode": (
                self.fastq_mode.value if isinstance(self.fastq_mode, FastqMode) else self.fastq_mode
            ),
            "gem_group": self.gem_group,
            "lanes": self.lanes,
            "library_type": self.library_type,
            "r1_length": self.r1_length,
            "r2_length": self.r2_length,
            "sample_indices": self.sample_indices,
            "sample_names": self.sample_names,
            "subsample_rate": self.subsample_rate,
            "fastq_id": self.fastq_id,
            "declared_platform": self.declared_platform,
            "read_path": self.read_path,
        }

    @classmethod
    def from_dict(cls, data: dict):  # noqa: ANN206
        """Create a SampleDef instance from a dictionary."""
        data = data.copy()
        obj = cls(
            fastq_mode=FastqMode(data.pop("fastq_mode")),
            read_path=data.pop("read_path"),
            gem_group=data.pop("gem_group", None),
            lanes=data.pop("lanes", None),
            library_type=data.pop("library_type", None),
            r1_length=data.pop("r1_length", None),
            r2_length=data.pop("r2_length", None),
            sample_indices=data.pop("sample_indices", None),
            sample_names=data.pop("sample_names", None),
            subsample_rate=data.pop("subsample_rate", None),
            fastq_id=data.pop("fastq_id", None),
            declared_platform=data.pop("declared_platform", None),
        )

        if data:
            unexpected_keys = ", ".join(data.keys())
            raise ValueError(f"Unexpected fields in data: {unexpected_keys}")  # noqa: TRY003
        else:
            return obj
