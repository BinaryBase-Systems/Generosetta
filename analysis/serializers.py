from rest_framework import serializers

from .models import AnalysisProject
from .validators import validate_file_extension, validate_file_size


class AnalysisInputSerializer(serializers.Serializer):
    INPUT_MODES = (
        ("auto", "Auto-detect"),
        ("dna", "DNA Sequence"),
        ("rna", "RNA Sequence"),
        ("protein", "Protein Sequence"),
        ("variant", "Variant (VCF / HGVS / rsID / Genomic)"),
        ("identifier", "Gene Symbol / Accession"),
    )
    GENOME_BUILDS = (("GRCh38", "GRCh38 (hg38)"), ("GRCh37", "GRCh37 (hg19)"))

    sequence_file = serializers.FileField(
        required=False,
        allow_null=True,
        validators=[validate_file_extension, validate_file_size],
    )
    raw_text = serializers.CharField(
        required=False,
        allow_blank=True,
        max_length=250_000,
        trim_whitespace=False,
    )
    input_mode = serializers.ChoiceField(choices=INPUT_MODES, default="auto", required=False)
    genome_build = serializers.ChoiceField(choices=GENOME_BUILDS, default="GRCh38", required=False)
    title = serializers.CharField(required=False, allow_blank=True, max_length=200, default="")
    genetic_code = serializers.IntegerField(required=False, min_value=0, max_value=33, default=0)
    tissue_context = serializers.CharField(required=False, allow_blank=True, max_length=120, default="")
    force_refresh = serializers.BooleanField(required=False, default=False)

    def validate(self, data):
        """Ensure exactly one non-empty input source (file OR raw text) is provided."""
        uploaded = data.get("sequence_file")
        raw_text = (data.get("raw_text") or "").strip()

        has_file = uploaded is not None
        has_text = bool(raw_text)

        if has_file and has_text:
            raise serializers.ValidationError(
                "Please provide either an uploaded file OR pasted text, not both."
            )
        if not has_file and not has_text:
            raise serializers.ValidationError("Please provide a sequence, variant, gene ID, or file.")

        if not has_text:
            data.pop("raw_text", None)
        if not has_file:
            data.pop("sequence_file", None)

        return data


class ProjectSummarySerializer(serializers.ModelSerializer):
    organism = serializers.SerializerMethodField()
    gene_symbol = serializers.SerializerMethodField()
    uniprot_id = serializers.SerializerMethodField()
    structure_source = serializers.SerializerMethodField()

    class Meta:
        model = AnalysisProject
        fields = [
            "id",
            "title",
            "input_type",
            "sequence_type",
            "status",
            "current_stage",
            "progress_pct",
            "error_message",
            "is_public",
            "organism",
            "gene_symbol",
            "uniprot_id",
            "structure_source",
            "created_at",
            "completed_at",
        ]

    def _result(self, obj):
        return getattr(obj, "result", None)

    def get_organism(self, obj) -> str | None:
        res = self._result(obj)
        return res.organism if res else None

    def get_gene_symbol(self, obj) -> str:
        res = self._result(obj)
        return res.gene_symbol if res else ""

    def get_uniprot_id(self, obj) -> str:
        res = self._result(obj)
        return res.uniprot_id if res else ""

    def get_structure_source(self, obj) -> str:
        res = self._result(obj)
        return res.structure_source if res else ""


class ProjectUpdateSerializer(serializers.ModelSerializer):
    class Meta:
        model = AnalysisProject
        fields = ["title", "is_public"]
