import os
from django.core.exceptions import ValidationError

VALID_EXTENSIONS = {".fasta", ".fa", ".fna", ".faa", ".fas", ".seq", ".txt", ".vcf"}
MAX_UPLOAD_BYTES = 250 * 1024  # 250 KB


def validate_file_extension(value):
    """Ensures uploaded sequence/variant files have a supported bioinformatics extension."""
    ext = os.path.splitext(value.name)[1].lower()
    if ext not in VALID_EXTENSIONS:
        allowed = ", ".join(sorted(VALID_EXTENSIONS))
        raise ValidationError(f"Unsupported file extension '{ext}'. Allowed: {allowed}")


def validate_file_size(value):
    """Limits uploaded file size to 250 KB for fast gene/variant-level analysis."""
    if value.size > MAX_UPLOAD_BYTES:
        raise ValidationError("File too large. Size must not exceed 250 KB.")
