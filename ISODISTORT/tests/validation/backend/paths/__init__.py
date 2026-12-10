"""Public fixed-directory pairing API; attributes reflect the shared path state."""

from . import service

__all__ = [
    "VALIDATE_ROOT",
    "COMPARE_ROOT",
    "ITEM_DIR",
    "TRUE_DIR",
    "DEFAULT_PATTERN",
    "BATCH_PAIRING_HINT",
    "experiment_data_dir",
    "webpage_archive_dir",
    "historical_archive_dir",
    "official_output_dir",
    "validation_output_path",
    "saved_web_exports_dir",
    "input_record_path",
    "resolve_input_record",
    "list_relative_cifs",
    "pairing_status",
    "format_unpaired_warning",
    "warn_unpaired_filenames",
    "resolve_pair",
]


def __getattr__(name):
    if name in __all__:
        return getattr(service, name)
    raise AttributeError(name)
