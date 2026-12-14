from django.contrib import admin
from .models import AnalysisProject, AnalysisResult


@admin.register(AnalysisProject)
class AnalysisProjectAdmin(admin.ModelAdmin):
    list_display = (
        "id",
        "title",
        "user",
        "input_type",
        "sequence_type",
        "status",
        "progress_pct",
        "is_public",
        "created_at",
    )
    list_filter = ("status", "input_type", "sequence_type", "is_public")
    search_fields = ("id", "title", "user__email", "sequence_hash")
    readonly_fields = ("id", "sequence_hash", "celery_task_id", "created_at", "updated_at", "completed_at")


@admin.register(AnalysisResult)
class AnalysisResultAdmin(admin.ModelAdmin):
    list_display = (
        "project",
        "organism",
        "gene_symbol",
        "uniprot_id",
        "ensembl_id",
        "structure_source",
    )
    search_fields = ("project__id", "organism", "gene_symbol", "uniprot_id", "ensembl_id")
    list_select_related = ("project",)
