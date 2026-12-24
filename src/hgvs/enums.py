"""Ordered categories for coordinates, validation, and variant mapping."""

from hgvs.utils.orderedenum import OrderedEnum


class Datum(OrderedEnum):
    """Reference point for a position."""

    SEQ_START = 1
    CDS_START = 2
    CDS_END = 3


class ValidationLevel(OrderedEnum):
    """Severity of a validation result."""

    VALID = 1
    WARNING = 2
    ERROR = 3


class PrevalidationLevel(OrderedEnum):
    """Checks to perform before mapping a variant."""

    NONE = 1
    INTRINSIC = 2
    EXTRINSIC = 3


class ShiftOverBoundaryPreference(OrderedEnum):
    """Preferred region when shifting across an exon boundary."""

    DEFAULT = 1
    INTRON = 2
    EXON = 3
