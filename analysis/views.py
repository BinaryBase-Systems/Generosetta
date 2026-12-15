import csv
import io
import json
import logging
import re
from typing import Any

from django.conf import settings
from django.contrib.auth.decorators import login_required
from django.core.cache import cache
from django.core.exceptions import ValidationError
from django.db import connection
from django.db.models import Q
from django.http import Http404, HttpResponse
from django.shortcuts import get_object_or_404, render
from django.utils import timezone as dj_timezone
from django.views.decorators.cache import never_cache
from drf_spectacular.types import OpenApiTypes
from drf_spectacular.utils import extend_schema
from rest_framework import status
from rest_framework.authtoken.models import Token
from rest_framework.parsers import FormParser, JSONParser, MultiPartParser
from rest_framework.permissions import IsAuthenticated
from rest_framework.response import Response
from rest_framework.throttling import AnonRateThrottle, UserRateThrottle
from rest_framework.views import APIView

from core.context_processors import build_og_meta

from .models import AnalysisProject, AnalysisResult
from .serializers import (
    AnalysisInputSerializer,
    ProjectSummarySerializer,
    ProjectUpdateSerializer,
)
from .services.ingest import IngestService
from .services.translation import COMMON_RESTRICTION_ENZYMES
from .tasks import run_analysis_pipeline

logger = logging.getLogger(__name__)


class AnalyzeAnonThrottle(AnonRateThrottle):
    scope = "analyze_anon"


class AnalyzeUserThrottle(UserRateThrottle):
    scope = "analyze_user"


class _FallbackRateMixin:
    default_rate: str = "600/hour"

    def get_rate(self):
        return self.THROTTLE_RATES.get(self.scope) or self.default_rate


class StatusAnonThrottle(_FallbackRateMixin, AnonRateThrottle):
    scope = "status_anon"
    default_rate = "600/hour"


class StatusUserThrottle(_FallbackRateMixin, UserRateThrottle):
    scope = "status_user"
    default_rate = "2400/hour"


class ExportAnonThrottle(_FallbackRateMixin, AnonRateThrottle):
    scope = "export_anon"
    default_rate = "60/hour"


class ExportUserThrottle(_FallbackRateMixin, UserRateThrottle):
    scope = "export_user"
    default_rate = "300/hour"


class TokenUserThrottle(_FallbackRateMixin, UserRateThrottle):
    scope = "token_user"
    default_rate = "20/hour"


def _csv_safe(val: Any) -> Any:
    """Neutralizes spreadsheet formula prefixes (=, +, -, @, tab, CR) on string CSV cells."""
    if isinstance(val, str) and val and val[0] in ("=", "+", "-", "@", "\t", "\r"):
        return f"'{val}"
    return val


def _sanitize_slug(raw: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9._-]", "_", (raw or "").strip())[:64].strip("._-")
    return slug or "export"


def _guest_ids(request) -> list[str]:
    return [str(x) for x in request.session.get("guest_project_ids", [])]


def _remember_guest_project(request, project_id) -> None:
    ids = _guest_ids(request)
    pid = str(project_id)
    if pid not in ids:
        ids.insert(0, pid)
    request.session["guest_project_ids"] = ids[:25]
    request.session.modified = True


def can_access_project(request, project: AnalysisProject) -> bool:
    """
    Enforces strict authorization (prevents IDOR):
      - Publicly shared projects are readable by anyone with the link
      - Authenticated owners can access their own projects
      - Staff/superusers can access for support
      - Guests can only access unowned projects created in their own session
    """
    if project.is_public:
        return True
    user = getattr(request, "user", None)
    if user and user.is_authenticated:
        if user.is_staff or project.user_id == user.id:
            return True
    if project.user_id is None and str(project.id) in _guest_ids(request):
        return True
    return False


def can_modify_project(request, project: AnalysisProject) -> bool:
    user = getattr(request, "user", None)
    if user and user.is_authenticated:
        return bool(user.is_staff or project.user_id == user.id)
    if project.user_id is None and str(project.id) in _guest_ids(request):
        return True
    return False


def _flatten_serializer_error(errors: Any) -> str:
    if isinstance(errors, dict):
        for field_name, msgs in errors.items():
            if isinstance(msgs, list) and msgs:
                prefix = "" if field_name == "non_field_errors" else f"{field_name}: "
                return f"{prefix}{msgs[0]}"
            if isinstance(msgs, str):
                return msgs
    elif isinstance(errors, list) and errors:
        return str(errors[0])
    return "Invalid request payload."


def index(request):
    """Main GeneRosetta 2.0 bioinformatics workbench."""
    recent_projects = []
    if request.user.is_authenticated:
        recent_projects = list(
            AnalysisProject.objects.filter(user=request.user)
            .select_related("result")
            .order_by("-created_at")[:6]
        )
    else:
        gids = _guest_ids(request)
        if gids:
            recent_projects = list(
                AnalysisProject.objects.filter(id__in=gids, user__isnull=True)
                .select_related("result")
                .order_by("-created_at")[:6]
            )

    return render(
        request,
        "index.html",
        {
            "recent_projects": recent_projects,
            "preload_project_id": "",
        },
    )


def project_detail_page(request, project_id):
    """Shareable / bookmarkable project dossier view."""
    project = get_object_or_404(AnalysisProject.objects.select_related("result"), id=project_id)
    if not can_access_project(request, project):
        raise Http404("Analysis project not found.")

    recent_projects = []
    if request.user.is_authenticated:
        recent_projects = list(
            AnalysisProject.objects.filter(user=request.user)
            .select_related("result")
            .order_by("-created_at")[:6]
        )

    result = getattr(project, "result", None)
    details = []
    if result:
        if result.gene_symbol:
            details.append(result.gene_symbol)
        if result.organism:
            details.append(result.organism)
        if result.uniprot_id:
            details.append(f"UniProt {result.uniprot_id}")
    detail_suffix = f" ({', '.join(details)})" if details else ""
    project_og_meta = build_og_meta(
        request,
        route_key="project_detail",
        overrides={
            "title": f"{project.title} | GeneRosetta",
            "og_title": f"{project.title}{detail_suffix} | GeneRosetta",
            "description": (
                f"GeneRosetta bioinformatics dossier for {project.title}{detail_suffix}: "
                "3D structure modeling, InterPro domains, QuickGO ontologies, HPA tissue expression, and variant annotations."
            ),
            "image_alt": f"GeneRosetta Analysis Dossier for {project.title}.",
        },
    )

    return render(
        request,
        "index.html",
        {
            "recent_projects": recent_projects,
            "preload_project_id": str(project.id),
            "og_meta": project_og_meta,
        },
    )


def docs_page(request):
    """Friendly platform guide, biological field reference, and API entry hub."""
    throttle_rates = getattr(settings, "REST_FRAMEWORK", {}).get("DEFAULT_THROTTLE_RATES", {})
    restriction_enzymes = [
        {"name": name, "motif": motif} for name, motif in COMMON_RESTRICTION_ENZYMES.items()
    ]
    return render(
        request,
        "docs.html",
        {
            "restriction_enzymes": restriction_enzymes,
            "throttle_rates": throttle_rates,
        },
    )


@never_cache
@login_required
def projects_dashboard(request):
    """Full searchable & filterable history dashboard for authenticated researchers."""
    qs = AnalysisProject.objects.filter(user=request.user).select_related("result")

    q = (request.GET.get("q") or "").strip()
    status_filter = (request.GET.get("status") or "").strip().upper()
    if q:
        qs = qs.filter(
            Q(title__icontains=q)
            | Q(result__organism__icontains=q)
            | Q(result__gene_symbol__icontains=q)
            | Q(result__uniprot_id__icontains=q)
        )
    if status_filter in {"PENDING", "PROCESSING", "COMPLETED", "FAILED"}:
        qs = qs.filter(status=status_filter)

    token_obj, _ = Token.objects.get_or_create(user=request.user)

    resp = render(
        request,
        "projects.html",
        {
            "projects": qs.order_by("-created_at")[:100],
            "query": q,
            "status_filter": status_filter,
            "api_token": token_obj.key,
        },
    )
    resp["Cache-Control"] = "no-store, private"
    return resp


class AnalyzeView(APIView):
    """
    POST /api/analyze/
    Accepts FASTA/VCF/TXT file upload OR pasted sequence/variant/identifier text.
    """

    parser_classes = [MultiPartParser, FormParser, JSONParser]
    throttle_classes = [AnalyzeAnonThrottle, AnalyzeUserThrottle]

    @extend_schema(request=AnalysisInputSerializer, responses={201: ProjectSummarySerializer})
    def post(self, request):
        serializer = AnalysisInputSerializer(data=request.data)
        if not serializer.is_valid():
            return Response(
                {
                    "error": _flatten_serializer_error(serializer.errors),
                    "details": serializer.errors,
                },
                status=status.HTTP_400_BAD_REQUEST,
            )

        try:
            payload = IngestService.process(serializer.validated_data)
        except ValidationError as exc:
            msg = exc.messages[0] if getattr(exc, "messages", None) else str(exc)
            return Response({"error": msg}, status=status.HTTP_400_BAD_REQUEST)

        user = request.user if request.user.is_authenticated else None
        force_refresh = bool(serializer.validated_data.get("force_refresh", False))

        # Check caller-scoped SHA-256 deduplication cache for instant repeat results
        cached_source = None
        if not force_refresh:
            if user is not None:
                cached_source = (
                    AnalysisProject.objects.filter(
                        user=user,
                        sequence_hash=payload.sequence_hash,
                        status="COMPLETED",
                    )
                    .select_related("result")
                    .order_by("-completed_at")
                    .first()
                )
            else:
                gids = _guest_ids(request)
                if gids:
                    cached_source = (
                        AnalysisProject.objects.filter(
                            id__in=gids,
                            user__isnull=True,
                            sequence_hash=payload.sequence_hash,
                            status="COMPLETED",
                        )
                        .select_related("result")
                        .order_by("-completed_at")
                        .first()
                    )

        project = AnalysisProject.objects.create(
            user=user,
            title=payload.title,
            input_type=payload.input_type,
            sequence_type=payload.sequence_type,
            input_sequence=payload.normalized_input,
            sequence_hash=payload.sequence_hash,
            input_metadata=payload.metadata,
            status="PENDING",
            current_stage="Queued for analysis",
            progress_pct=5,
        )

        if user is None:
            _remember_guest_project(request, project.id)

        # Clone cached completed result cleanly so each user owns their own isolated record
        if cached_source is not None and hasattr(cached_source, "result"):
            src_res = cached_source.result
            provenance = dict(src_res.provenance or {})
            provenance["cache_hit"] = True
            AnalysisResult.objects.create(
                project=project,
                organism=src_res.organism,
                gene_symbol=src_res.gene_symbol,
                taxon_id=src_res.taxon_id,
                uniprot_id=src_res.uniprot_id,
                ensembl_id=src_res.ensembl_id,
                translated_sequence=src_res.translated_sequence,
                structure_source=src_res.structure_source,
                pdb_data=src_res.pdb_data,
                report=src_res.report,
                provenance=provenance,
            )
            project.title = project.title or cached_source.title
            project.status = "COMPLETED"
            project.current_stage = "Completed (Cached)"
            project.progress_pct = 100
            project.completed_at = dj_timezone.now()
            project.save(update_fields=["title", "status", "current_stage", "progress_pct", "completed_at"])

            return Response(
                {
                    "id": str(project.id),
                    "status": project.status,
                    "title": project.title,
                    "cache_hit": True,
                    "message": "Instant result loaded from verified sequence cache.",
                },
                status=status.HTTP_201_CREATED,
            )

        async_result = run_analysis_pipeline.delay(str(project.id))
        if getattr(async_result, "id", None):
            AnalysisProject.objects.filter(id=project.id).update(celery_task_id=str(async_result.id))

        # Refresh in case CELERY_TASK_ALWAYS_EAGER completed synchronously
        project.refresh_from_db()

        return Response(
            {
                "id": str(project.id),
                "status": project.status,
                "title": project.title,
                "current_stage": project.current_stage,
                "progress_pct": project.progress_pct,
                "cache_hit": False,
                "message": "Biological input accepted. Analysis pipeline started.",
            },
            status=status.HTTP_201_CREATED,
        )


class ProjectStatusView(APIView):
    """
    GET /api/status/{uuid}/
    Ownership-enforced polling and full dossier retrieval endpoint.
    """

    throttle_classes = [StatusAnonThrottle, StatusUserThrottle]

    @extend_schema(operation_id="project_status_retrieve", responses={200: OpenApiTypes.OBJECT})
    def get(self, request, project_id):
        project = get_object_or_404(AnalysisProject.objects.select_related("result"), id=project_id)
        if not can_access_project(request, project):
            return Response(
                {"error": "You do not have permission to access this analysis project."},
                status=status.HTTP_403_FORBIDDEN,
            )

        data: dict[str, Any] = {
            "id": str(project.id),
            "title": project.title,
            "input_type": project.input_type,
            "sequence_type": project.sequence_type,
            "status": project.status,
            "current_stage": project.current_stage,
            "progress_pct": project.progress_pct,
            "error_message": project.error_message,
            "is_public": project.is_public,
            "can_modify": can_modify_project(request, project),
            "created_at": project.created_at.isoformat(),
            "completed_at": project.completed_at.isoformat() if project.completed_at else None,
            "organism": None,
            "gene_symbol": "",
            "uniprot_id": "",
            "ensembl_id": "",
            "structure_source": "",
            "pdb_data": None,
            "report": None,
            "provenance": None,
        }

        if hasattr(project, "result"):
            res = project.result
            data["organism"] = res.organism
            data["gene_symbol"] = res.gene_symbol
            data["uniprot_id"] = res.uniprot_id
            data["ensembl_id"] = res.ensembl_id
            data["structure_source"] = res.structure_source
            if project.status == "COMPLETED":
                data["pdb_data"] = res.pdb_data
                data["report"] = res.report
                data["provenance"] = res.provenance

        return Response(data)


class ProjectListView(APIView):
    """GET /api/projects/ — Lists the caller's projects (authenticated user or active guest session)."""

    @extend_schema(operation_id="projects_list", responses={200: ProjectSummarySerializer(many=True)})
    def get(self, request):
        if request.user.is_authenticated:
            qs = AnalysisProject.objects.filter(user=request.user).select_related("result")
        else:
            gids = _guest_ids(request)
            qs = AnalysisProject.objects.filter(id__in=gids, user__isnull=True).select_related("result")

        serializer = ProjectSummarySerializer(qs.order_by("-created_at")[:50], many=True)
        return Response({"count": len(serializer.data), "results": serializer.data})


class ProjectDetailAPIView(APIView):
    """GET/PATCH/DELETE /api/projects/{uuid}/ — Manage project title, public sharing, or deletion."""

    @extend_schema(operation_id="project_detail_retrieve", responses={200: ProjectSummarySerializer})
    def get(self, request, project_id):
        project = get_object_or_404(AnalysisProject.objects.select_related("result"), id=project_id)
        if not can_access_project(request, project):
            return Response({"error": "Access denied."}, status=status.HTTP_403_FORBIDDEN)
        return Response(ProjectSummarySerializer(project).data)

    @extend_schema(
        operation_id="project_detail_update",
        request=ProjectUpdateSerializer,
        responses={200: ProjectSummarySerializer},
    )
    def patch(self, request, project_id):
        project = get_object_or_404(AnalysisProject, id=project_id)
        if not can_modify_project(request, project):
            return Response({"error": "Only the project owner can modify this project."}, status=status.HTTP_403_FORBIDDEN)
        serializer = ProjectUpdateSerializer(project, data=request.data, partial=True)
        if not serializer.is_valid():
            return Response({"error": _flatten_serializer_error(serializer.errors)}, status=status.HTTP_400_BAD_REQUEST)
        serializer.save()
        return Response(ProjectSummarySerializer(project).data)

    @extend_schema(operation_id="project_detail_delete", responses={204: None})
    def delete(self, request, project_id):
        project = get_object_or_404(AnalysisProject, id=project_id)
        if not can_modify_project(request, project):
            return Response({"error": "Only the project owner can delete this project."}, status=status.HTTP_403_FORBIDDEN)
        project.delete()
        return Response(status=status.HTTP_204_NO_CONTENT)


class ProjectExportView(APIView):
    """
    GET /api/projects/{uuid}/export/{fmt}/
    Exports completed analysis artifacts in json, md, pdb, fasta, or csv format.
    """

    throttle_classes = [ExportAnonThrottle, ExportUserThrottle]

    @extend_schema(operation_id="project_export_download", responses={200: OpenApiTypes.BINARY})
    def get(self, request, project_id, fmt: str):
        project = get_object_or_404(AnalysisProject.objects.select_related("result"), id=project_id)
        if not can_access_project(request, project):
            return Response({"error": "Access denied."}, status=status.HTTP_403_FORBIDDEN)
        if project.status != "COMPLETED" or not hasattr(project, "result"):
            return Response({"error": "Analysis is not yet completed."}, status=status.HTTP_400_BAD_REQUEST)

        res = project.result
        slug = _sanitize_slug(res.gene_symbol or str(project.id)[:8])
        fmt = fmt.lower()

        if fmt == "json":
            export_obj = {
                "id": str(project.id),
                "title": project.title,
                "organism": res.organism,
                "gene_symbol": res.gene_symbol,
                "uniprot_id": res.uniprot_id,
                "ensembl_id": res.ensembl_id,
                "structure_source": res.structure_source,
                "provenance": res.provenance,
                "report": res.report,
            }
            resp = HttpResponse(json.dumps(export_obj, indent=2), content_type="application/json")
            resp["Content-Disposition"] = f'attachment; filename="generosetta_{slug}.json"'
            return resp

        if fmt == "md":
            rep = res.report or {}
            md_body = (
                f"# GeneRosetta Report: {project.title or slug}\n\n"
                f"**Project ID:** `{project.id}`  \n"
                f"**Organism:** {res.organism or 'Unknown'}  \n"
                f"**Gene:** `{res.gene_symbol or 'N/A'}` | **UniProt:** `{res.uniprot_id or 'N/A'}` | **Ensembl:** `{res.ensembl_id or 'N/A'}`\n\n"
                f"---\n\n{rep.get('narrative_plain') or rep.get('text') or ''}\n\n"
                f"---\n\n{rep.get('narrative_technical') or ''}\n"
            )
            resp = HttpResponse(md_body, content_type="text/markdown; charset=utf-8")
            resp["Content-Disposition"] = f'attachment; filename="generosetta_{slug}.md"'
            return resp

        if fmt == "pdb":
            if not res.pdb_data:
                return Response({"error": "No 3D PDB coordinates are available for this project."}, status=status.HTTP_404_NOT_FOUND)
            resp = HttpResponse(res.pdb_data, content_type="chemical/x-pdb")
            resp["Content-Disposition"] = f'attachment; filename="generosetta_{slug}.pdb"'
            return resp

        if fmt == "fasta":
            seq = (res.translated_sequence or "").strip()
            if not seq and project.sequence_type in {"DNA", "RNA", "PROTEIN"}:
                seq = (project.input_sequence or "").strip()
            if not seq:
                return Response(
                    {"error": "No protein or nucleotide sequence is available for FASTA export (e.g., non-coding variant)."},
                    status=status.HTTP_404_NOT_FOUND,
                )
            wrapped = "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70))
            fasta_txt = f">{slug} | {res.organism or 'Unknown'} | UniProt:{res.uniprot_id or 'N/A'}\n{wrapped}\n"
            resp = HttpResponse(fasta_txt, content_type="text/plain; charset=utf-8")
            resp["Content-Disposition"] = f'attachment; filename="generosetta_{slug}.fasta"'
            return resp

        if fmt == "csv":
            buf = io.StringIO()
            writer = csv.writer(buf)
            dossier = (res.report or {}).get("data") or {}
            muts = dossier.get("mutations") or []
            veps = dossier.get("vcf_vep_summary") or []

            if veps:
                writer.writerow([
                    "variant", "gene", "consequence", "impact", "alphamissense_score",
                    "alphamissense_class", "sift", "polyphen", "hgvsp",
                    "mass_delta", "charge_delta", "hydropathy_delta", "blosum62",
                    "grantham_distance", "burial_class",
                ])
                mut_by_pos = {m.get("position"): m for m in muts if m.get("position") is not None}
                for v in veps:
                    matched_m = mut_by_pos.get(v.get("protein_position")) or (muts[0] if len(veps) == 1 and muts else {})
                    bp = (matched_m or {}).get("biophysics") or {}
                    ctx = (matched_m or {}).get("structure_context") or {}
                    writer.writerow([
                        _csv_safe(v.get("resolved_variant_str") or v.get("input")),
                        _csv_safe(v.get("gene_symbol")),
                        _csv_safe(v.get("most_severe_consequence")),
                        _csv_safe(v.get("impact")),
                        v.get("alphamissense_score"),
                        _csv_safe(v.get("alphamissense_class")),
                        _csv_safe(v.get("sift_prediction")),
                        _csv_safe(v.get("polyphen_prediction")),
                        _csv_safe(v.get("hgvsp")),
                        bp.get("mass_delta"),
                        bp.get("charge_delta"),
                        bp.get("hydropathy_delta"),
                        bp.get("blosum62"),
                        bp.get("grantham_distance"),
                        _csv_safe(ctx.get("burial_class")),
                    ])
            else:
                writer.writerow([
                    "gene", "position", "old_aa", "new_aa", "hgvs_p",
                    "mass_delta", "charge_delta", "hydropathy_delta",
                    "blosum62", "grantham_distance", "burial_class",
                ])
                for m in muts:
                    bp = m.get("biophysics") or {}
                    ctx = m.get("structure_context") or {}
                    writer.writerow([
                        _csv_safe(m.get("gene") or res.gene_symbol),
                        m.get("position"),
                        _csv_safe(m.get("old_aa")),
                        _csv_safe(m.get("new_aa")),
                        _csv_safe(m.get("hgvs_p")),
                        bp.get("mass_delta"),
                        bp.get("charge_delta"),
                        bp.get("hydropathy_delta"),
                        bp.get("blosum62"),
                        bp.get("grantham_distance"),
                        _csv_safe(ctx.get("burial_class")),
                    ])
            resp = HttpResponse(buf.getvalue(), content_type="text/csv; charset=utf-8")
            resp["Content-Disposition"] = f'attachment; filename="generosetta_{slug}_variants.csv"'
            return resp

        return Response({"error": "Unsupported export format. Use json, md, pdb, fasta, or csv."}, status=status.HTTP_400_BAD_REQUEST)


class APITokenView(APIView):
    """GET/POST /api/token/ — Retrieve or rotate the authenticated researcher's API token."""

    permission_classes = [IsAuthenticated]
    throttle_classes = [TokenUserThrottle]

    @extend_schema(operation_id="api_token_retrieve", responses={200: OpenApiTypes.OBJECT})
    def get(self, request):
        token, _ = Token.objects.get_or_create(user=request.user)
        resp = Response({"token": token.key})
        resp["Cache-Control"] = "no-store, private"
        return resp

    @extend_schema(operation_id="api_token_rotate", request=None, responses={201: OpenApiTypes.OBJECT})
    def post(self, request):
        Token.objects.filter(user=request.user).delete()
        token = Token.objects.create(user=request.user)
        resp = Response({"token": token.key}, status=status.HTTP_201_CREATED)
        resp["Cache-Control"] = "no-store, private"
        return resp


class HealthCheckView(APIView):
    """GET /api/health/ — Container & load-balancer health check verifying DB and cache."""

    throttle_classes = []

    @extend_schema(operation_id="health_check", responses={200: OpenApiTypes.OBJECT})
    def get(self, request):
        checks: dict[str, str] = {"database": "ok", "cache": "ok"}
        healthy = True

        try:
            with connection.cursor() as cursor:
                cursor.execute("SELECT 1")
        except Exception as exc:
            logger.warning("Healthcheck database check failed: %s", exc)
            checks["database"] = "error"
            healthy = False

        try:
            cache.set("gr:healthcheck", "1", timeout=10)
            if cache.get("gr:healthcheck") != "1":
                raise RuntimeError("cache readback mismatch")
        except Exception as exc:
            logger.warning("Healthcheck cache check failed: %s", exc)
            checks["cache"] = "error"
            healthy = False

        return Response(
            {"status": "healthy" if healthy else "degraded", "checks": checks},
            status=status.HTTP_200_OK if healthy else status.HTTP_503_SERVICE_UNAVAILABLE,
        )
