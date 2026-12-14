import uuid
from django.conf import settings
from django.db import models


class AnalysisProject(models.Model):
    """
    The 'Ticket'. Created immediately when a user submits sequence, variant, or identifier data.
    """

    INPUT_TYPES = (
        ("FASTA", "FASTA File / Sequence"),
        ("VCF", "VCF Variant File"),
        ("TEXT", "Raw Nucleotide Sequence"),
        ("PROTEIN", "Protein Sequence"),
        ("VARIANT", "Variant Notation (HGVS / rsID / Genomic)"),
        ("IDENTIFIER", "Gene Symbol / Database Accession"),
    )

    SEQUENCE_TYPES = (
        ("DNA", "DNA"),
        ("RNA", "RNA"),
        ("PROTEIN", "Protein"),
        ("VARIANT", "Genomic Variant"),
        ("UNKNOWN", "Unknown"),
    )

    STATUS_CHOICES = (
        ("PENDING", "Pending"),
        ("PROCESSING", "Processing"),
        ("COMPLETED", "Completed"),
        ("FAILED", "Failed"),
    )

    id = models.UUIDField(primary_key=True, default=uuid.uuid4, editable=False)
    user = models.ForeignKey(
        settings.AUTH_USER_MODEL,
        on_delete=models.CASCADE,
        null=True,
        blank=True,
        related_name="analysis_projects",
    )

    title = models.CharField(max_length=200, blank=True, default="")
    input_type = models.CharField(max_length=16, choices=INPUT_TYPES)
    sequence_type = models.CharField(max_length=16, choices=SEQUENCE_TYPES, default="DNA")
    input_sequence = models.TextField(help_text="Normalized sequence, variant list, or identifier")
    sequence_hash = models.CharField(max_length=64, blank=True, default="", db_index=True)
    input_metadata = models.JSONField(default=dict, blank=True)

    status = models.CharField(max_length=20, choices=STATUS_CHOICES, default="PENDING")
    current_stage = models.CharField(max_length=120, blank=True, default="Queued")
    progress_pct = models.PositiveSmallIntegerField(default=0)
    error_message = models.TextField(blank=True, default="")
    celery_task_id = models.CharField(max_length=255, blank=True, default="")

    is_public = models.BooleanField(
        default=False,
        help_text="Allow read-only access via permalink without authentication",
    )

    created_at = models.DateTimeField(auto_now_add=True)
    updated_at = models.DateTimeField(auto_now=True)
    completed_at = models.DateTimeField(null=True, blank=True)

    class Meta:
        ordering = ["-created_at"]
        indexes = [
            models.Index(fields=["user", "status", "-created_at"], name="idx_proj_user_status_date"),
            models.Index(fields=["sequence_hash", "status"], name="idx_proj_hash_status"),
        ]

    def __str__(self):
        label = self.title or str(self.id)[:8]
        return f"{label} ({self.status})"


class AnalysisResult(models.Model):
    """
    The 'Outcome'. Populated by the async bioinformatics pipeline.
    """

    project = models.OneToOneField(
        AnalysisProject,
        on_delete=models.CASCADE,
        related_name="result",
    )

    organism = models.CharField(max_length=255, blank=True, null=True)
    gene_symbol = models.CharField(max_length=64, blank=True, default="")
    taxon_id = models.PositiveIntegerField(null=True, blank=True)
    uniprot_id = models.CharField(max_length=32, blank=True, default="")
    ensembl_id = models.CharField(max_length=32, blank=True, default="")

    translated_sequence = models.TextField(blank=True, default="")
    structure_source = models.CharField(max_length=100, blank=True, default="")
    pdb_data = models.TextField(blank=True, null=True, help_text="Raw PDB string for 3D rendering")

    # Structured narrative + multi-database biological dossier
    report = models.JSONField(default=dict, blank=True)
    provenance = models.JSONField(default=dict, blank=True)

    def __str__(self):
        return f"Result for {self.project.id} ({self.gene_symbol or self.organism or 'Pending'})"
