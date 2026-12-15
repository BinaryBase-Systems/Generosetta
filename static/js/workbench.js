/* GeneRosetta Interactive Multi-Omics Workbench */
(() => {
  "use strict";

  // ---------------------------------------------------------------------------
  // Curated One-Click Biological Presets
  // ---------------------------------------------------------------------------
  const PRESETS = {
    tp53_variant: {
      mode: "variant",
      title: "TP53 p.R248Q Hotspot Missense",
      tissue: "Colon",
      text: "TP53 p.R248Q",
    },
    genomic_snv: {
      mode: "variant",
      title: "TP53 GRCh38 Genomic Variant",
      tissue: "Liver",
      text: "chr17:7674220:C>T",
    },
    alphagenome_reg: {
      mode: "variant",
      title: "Regulatory Variant (AlphaGenome)",
      tissue: "K562",
      text: "chr9:128225994:G>A",
    },
    human_ins: {
      mode: "identifier",
      title: "Human Insulin (INS)",
      tissue: "Pancreas",
      text: "INS",
    },
    mutant_fasta: {
      mode: "dna",
      title: "Human INS CDS (R89C Point Mutation)",
      tissue: "Pancreas",
      // Human INS CDS with a deliberate C>T substitution at codon 89 (CGC -> TGC, p.Arg89Cys)
      text:
        ">Human_INS_R89C_mutant_CDS\n" +
        "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGAC\n" +
        "CCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTAC\n" +
        "CTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGAC\n" +
        "CTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTG\n" +
        "GCCCTGGAGGGGTCCCTGCAGAAGTGCGGCATCGTGGAACAATGCTGTACCAGCATCTGC\n" +
        "TCCCTCTACCAGCTGGAGAACTACTGCAACTAG",
    },
    ecoli_lacz: {
      mode: "identifier",
      title: "E. coli Beta-Galactosidase (LacZ)",
      tissue: "",
      text: "P00722",
    },
  };

  // ---------------------------------------------------------------------------
  // Safe HTML & Sanitization (Modern Web Guidance: Sanitizer API + DOMPurify)
  // ---------------------------------------------------------------------------
  function escapeHtml(val) {
    return String(val ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function safeUrl(url) {
    if (!url) return "#";
    try {
      const parsed = new URL(String(url), window.location.origin);
      if (parsed.protocol === "https:" || parsed.protocol === "http:") {
        return parsed.href;
      }
    } catch (_) {
      return "#";
    }
    return "#";
  }

  const ALLOWED_MD_TAGS = [
    "h1", "h2", "h3", "h4", "p", "strong", "em", "code", "pre",
    "ul", "ol", "li", "a", "br", "hr", "blockquote", "span",
  ];
  const ALLOWED_MD_ATTRS = ["href", "target", "rel", "class"];

  function safeSetMarkdown(el, markdownText) {
    if (!el) return;
    const rawHtml =
      typeof window.marked !== "undefined"
        ? window.marked.parse(String(markdownText || ""))
        : `<p>${escapeHtml(markdownText || "")}</p>`;

    if (typeof window.DOMPurify !== "undefined") {
      el.innerHTML = window.DOMPurify.sanitize(rawHtml, {
        ALLOWED_TAGS: ALLOWED_MD_TAGS,
        ALLOWED_ATTR: ALLOWED_MD_ATTRS,
        ALLOW_ARIA_ATTR: false,
        ALLOW_DATA_ATTR: false,
      });
    } else {
      el.textContent = String(markdownText || "");
    }
  }

  function formatTopPercentile(val) {
    const n = Number(val);
    if (!Number.isFinite(n)) return "-";
    return n < 0.01 ? "Top <0.01%" : `Top ${n.toFixed(2)}%`;
  }

  function isPredictedStructure(struct) {
    if (!struct) return true;
    if (typeof struct.is_predicted === "boolean") return struct.is_predicted;
    return !String(struct.source || "").toLowerCase().includes("rcsb");
  }

  // ---------------------------------------------------------------------------
  // State
  // ---------------------------------------------------------------------------
  let activePollTimer = null;
  let activeElapsedTimer = null;
  let activeAbortController = null;
  let currentProjectData = null;
  let narrativeMode = "plain";
  let viewer = null;
  let isSpinning = false;
  let pending3DRender = false;

  // DOM References
  const root = document.getElementById("workbench-root");
  const form = document.getElementById("analyze-form");
  const uploadSec = document.getElementById("upload-section");
  const loadingSec = document.getElementById("loading-section");
  const resultSec = document.getElementById("results-section");
  const errorBanner = document.getElementById("error-banner");
  const errorText = document.getElementById("error-text");
  const rawTextarea = document.getElementById("raw-text-input");
  const charCounter = document.getElementById("char-counter");
  const fileInput = document.getElementById("sequence-file-input");
  const dropzone = document.getElementById("file-dropzone");
  const dropzoneEmpty = document.getElementById("dropzone-empty");
  const dropzoneSelected = document.getElementById("dropzone-selected");
  const selectedFileName = document.getElementById("selected-file-name");
  const selectedFileSize = document.getElementById("selected-file-size");
  const launchBtn = document.getElementById("launch-btn");

  const loadingStageEl = document.getElementById("loading-stage");
  const loadingProgressEl = document.getElementById("loading-progress");
  const loadingPctEl = document.getElementById("loading-pct");
  const loadingElapsedEl = document.getElementById("loading-elapsed");

  const csrfToken = form?.querySelector('[name="csrfmiddlewaretoken"]')?.value || "";

  // ---------------------------------------------------------------------------
  // Polling & Error Helpers
  // ---------------------------------------------------------------------------
  function formatElapsed(totalSeconds) {
    const secs = Math.max(0, Math.floor(totalSeconds));
    if (secs < 60) return `${secs}s`;
    const mins = Math.floor(secs / 60);
    const rem = secs % 60;
    return `${mins}m ${String(rem).padStart(2, "0")}s`;
  }

  function startElapsedTimer(startTimestamp = Date.now()) {
    if (activeElapsedTimer) {
      clearInterval(activeElapsedTimer);
      activeElapsedTimer = null;
    }
    const renderElapsed = () => {
      const sec = Math.floor((Date.now() - startTimestamp) / 1000);
      if (loadingElapsedEl) loadingElapsedEl.textContent = `Elapsed: ${formatElapsed(sec)}`;
    };
    renderElapsed();
    activeElapsedTimer = setInterval(renderElapsed, 500);
  }

  function stopPolling({ keepElapsed = false } = {}) {
    if (activePollTimer) {
      clearTimeout(activePollTimer);
      activePollTimer = null;
    }
    if (!keepElapsed && activeElapsedTimer) {
      clearInterval(activeElapsedTimer);
      activeElapsedTimer = null;
    }
    if (activeAbortController) {
      activeAbortController.abort();
      activeAbortController = null;
    }
  }

  function showError(message) {
    stopPolling();
    loadingSec?.classList.add("hidden");
    resultSec?.classList.add("hidden");
    uploadSec?.classList.remove("hidden");
    if (launchBtn) launchBtn.disabled = false;

    if (errorText) errorText.textContent = message;
    errorBanner?.classList.remove("hidden");
    window.scrollTo({ top: 0, behavior: "smooth" });
  }

  function clearError() {
    errorBanner?.classList.add("hidden");
  }

  function resetToUpload() {
    stopPolling();
    clearError();
    resultSec?.classList.add("hidden");
    loadingSec?.classList.add("hidden");
    uploadSec?.classList.remove("hidden");
    if (launchBtn) launchBtn.disabled = false;
    if (window.location.pathname.startsWith("/projects/")) {
      window.history.pushState({}, "", "/");
    }
    window.scrollTo({ top: 0, behavior: "smooth" });
  }

  // ---------------------------------------------------------------------------
  // Accessible Tab System (Modern Web Guidance)
  // ---------------------------------------------------------------------------
  const tablist = document.getElementById("dossier-tablist");
  const tabs = Array.from(tablist?.querySelectorAll('[role="tab"]') || []);
  const panels = tabs.map((t) => document.getElementById(t.dataset.panel)).filter(Boolean);

  function selectTab(targetTab, moveFocus = false) {
    tabs.forEach((tab) => {
      const selected = tab === targetTab;
      tab.setAttribute("aria-selected", String(selected));
      tab.tabIndex = selected ? 0 : -1;
      const panel = document.getElementById(tab.dataset.panel);
      if (panel) {
        if (selected) {
          panel.removeAttribute("hidden");
          panel.tabIndex = 0;
        } else {
          panel.setAttribute("hidden", "until-found");
          panel.removeAttribute("tabindex");
        }
      }
    });
    targetTab.scrollIntoView({ block: "nearest", inline: "nearest" });
    if (moveFocus) targetTab.focus();

    // Ensure WebGL 3Dmol resizes cleanly once the structure panel becomes visible
    if (targetTab.dataset.panel === "panel-structure") {
      setTimeout(() => {
        if (pending3DRender && currentProjectData) {
          render3DStructure(currentProjectData);
          pending3DRender = false;
        } else if (viewer) {
          viewer.resize();
          viewer.render();
        }
      }, 40);
    }
  }

  tabs.forEach((tab, idx) => {
    tab.addEventListener("click", () => selectTab(tab, false));
    tab.addEventListener("keydown", (e) => {
      let nextIdx = null;
      if (e.key === "ArrowRight") nextIdx = (idx + 1) % tabs.length;
      else if (e.key === "ArrowLeft") nextIdx = (idx - 1 + tabs.length) % tabs.length;
      else if (e.key === "Home") nextIdx = 0;
      else if (e.key === "End") nextIdx = tabs.length - 1;
      if (nextIdx !== null) {
        e.preventDefault();
        selectTab(tabs[nextIdx], true);
      }
    });
  });

  // Sync tab selection when browser Find-in-Page matches inside hidden="until-found"
  panels.forEach((panel) => {
    panel.addEventListener("beforematch", () => {
      const owner = tabs.find((t) => t.dataset.panel === panel.id);
      if (owner) selectTab(owner, false);
    });
  });

  // ---------------------------------------------------------------------------
  // Input Studio Interactions (File Dropzone, Counter, Presets)
  // ---------------------------------------------------------------------------
  rawTextarea?.addEventListener("input", () => {
    if (charCounter) charCounter.textContent = `${rawTextarea.value.length.toLocaleString()} chars`;
    if (rawTextarea.value.trim() && fileInput?.files?.length) {
      clearSelectedFile();
    }
  });

  function showSelectedFile(file) {
    if (!file) return;
    if (selectedFileName) selectedFileName.textContent = file.name;
    if (selectedFileSize) selectedFileSize.textContent = `${(file.size / 1024).toFixed(1)} KB`;
    dropzoneEmpty?.classList.add("hidden");
    dropzoneSelected?.classList.remove("hidden");
    dropzoneSelected?.classList.add("flex");
    if (rawTextarea) {
      rawTextarea.value = "";
      if (charCounter) charCounter.textContent = "0 chars";
    }
  }

  function clearSelectedFile() {
    if (fileInput) fileInput.value = "";
    dropzoneEmpty?.classList.remove("hidden");
    dropzoneSelected?.classList.add("hidden");
    dropzoneSelected?.classList.remove("flex");
  }

  dropzone?.addEventListener("click", (e) => {
    if (e.target.id !== "clear-file-btn") fileInput?.click();
  });
  fileInput?.addEventListener("change", () => {
    if (fileInput.files?.[0]) showSelectedFile(fileInput.files[0]);
  });
  document.getElementById("clear-file-btn")?.addEventListener("click", (e) => {
    e.stopPropagation();
    clearSelectedFile();
  });

  ["dragenter", "dragover"].forEach((evt) => {
    dropzone?.addEventListener(evt, (e) => {
      e.preventDefault();
      dropzone.classList.add("gr-dropzone-active");
    });
  });
  ["dragleave", "drop"].forEach((evt) => {
    dropzone?.addEventListener(evt, (e) => {
      e.preventDefault();
      dropzone.classList.remove("gr-dropzone-active");
    });
  });
  dropzone?.addEventListener("drop", (e) => {
    const file = e.dataTransfer?.files?.[0];
    if (file && fileInput) {
      const dt = new DataTransfer();
      dt.items.add(file);
      fileInput.files = dt.files;
      showSelectedFile(file);
    }
  });

  // Curated 1-click presets
  document.querySelectorAll(".preset-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      const preset = PRESETS[btn.dataset.preset];
      if (!preset) return;
      clearSelectedFile();
      clearError();
      if (rawTextarea) {
        rawTextarea.value = preset.text;
        if (charCounter) charCounter.textContent = `${preset.text.length.toLocaleString()} chars`;
      }
      const modeRadio = form?.querySelector(`input[name="input_mode"][value="${preset.mode}"]`);
      if (modeRadio) modeRadio.checked = true;
      const titleInput = document.getElementById("opt-title");
      if (titleInput) titleInput.value = preset.title || "";
      const tissueInput = document.getElementById("opt-tissue");
      if (tissueInput) tissueInput.value = preset.tissue || "";
      rawTextarea?.focus();
    });
  });

  // Recent history cards
  document.querySelectorAll(".history-card").forEach((card) => {
    card.addEventListener("click", () => {
      const id = card.dataset.historyId;
      if (id) loadProject(id);
    });
  });

  document.getElementById("dismiss-error-btn")?.addEventListener("click", clearError);
  document.getElementById("cancel-poll-btn")?.addEventListener("click", resetToUpload);
  document.getElementById("new-analysis-btn")?.addEventListener("click", resetToUpload);

  // ---------------------------------------------------------------------------
  // Form Submission (Supports both Multipart File Upload & Text)
  // ---------------------------------------------------------------------------
  form?.addEventListener("submit", async (e) => {
    e.preventDefault();
    clearError();

    const hasFile = Boolean(fileInput?.files?.length);
    const hasText = Boolean(rawTextarea?.value?.trim());

    if (!hasFile && !hasText) {
      showError("Please paste a DNA/RNA/protein sequence, variant, gene ID, or drop a FASTA/VCF file.");
      rawTextarea?.focus();
      return;
    }

    if (launchBtn) launchBtn.disabled = true;
    const fd = new FormData(form);
    if (!hasFile) fd.delete("sequence_file");
    if (!hasText) fd.delete("raw_text");

    transitionToLoading("Submitting biological payload…", 8);

    try {
      const res = await fetch("/api/analyze/", {
        method: "POST",
        headers: { "X-CSRFToken": csrfToken },
        body: fd,
      });
      const data = await res.json();
      if (!res.ok) {
        throw new Error(data.error || "Server rejected the request.");
      }

      if (data.status === "COMPLETED") {
        await loadProject(data.id);
      } else {
        startPolling(data.id);
      }
    } catch (err) {
      showError(err.message || "Failed to submit analysis.");
    }
  });

  // ---------------------------------------------------------------------------
  // Live Stage Polling (Single-Flight, Backoff, Timeout Cap)
  // ---------------------------------------------------------------------------
  function transitionToLoading(stageText, pct) {
    uploadSec?.classList.add("hidden");
    resultSec?.classList.add("hidden");
    loadingSec?.classList.remove("hidden");
    updateProgressUI(stageText, pct);
    startElapsedTimer(Date.now());
    window.scrollTo({ top: 0, behavior: "smooth" });
  }

  function updateProgressUI(stageText, pct) {
    if (loadingStageEl && stageText) loadingStageEl.textContent = stageText;
    const clamped = Math.min(100, Math.max(0, Number(pct) || 0));
    if (loadingProgressEl) loadingProgressEl.value = clamped;
    if (loadingPctEl) loadingPctEl.textContent = `${clamped}%`;
  }

  async function loadProject(uuid) {
    stopPolling();
    clearError();
    transitionToLoading("Loading analysis dossier…", 50);

    try {
      const res = await fetch(`/api/status/${encodeURIComponent(uuid)}/`);
      const data = await res.json();
      if (!res.ok) {
        throw new Error(data.error || "Could not load this analysis project.");
      }
      if (data.status === "COMPLETED") {
        stopPolling();
        renderResults(data);
      } else if (data.status === "PENDING" || data.status === "PROCESSING") {
        startPolling(uuid);
      } else {
        showError(data.error_message || "This analysis failed during processing.");
      }
    } catch (err) {
      showError(err.message || "Could not fetch project details.");
    }
  }

  function startPolling(uuid) {
    stopPolling({ keepElapsed: true });
    if (!activeElapsedTimer) {
      startElapsedTimer(Date.now());
    }
    activeAbortController = new AbortController();
    const signal = activeAbortController.signal;
    let attempts = 0;
    let consecutiveNetErrors = 0;
    const maxAttempts = 100; // 15x2s + 30x3s + 55x5s = ~6.5 minutes cap
    const deadline = Date.now() + 8 * 60 * 1000; // hard wall-clock cap (covers 429 waits)
    const nextDelay = () => (attempts <= 15 ? 2000 : attempts <= 45 ? 3000 : 5000);

    async function tick() {
      if (signal.aborted) return;
      attempts += 1;
      if (attempts > maxAttempts || Date.now() > deadline) {
        showError("Analysis timed out while waiting for background worker. Please try again or check project history.");
        return;
      }

      try {
        const res = await fetch(`/api/status/${encodeURIComponent(uuid)}/`, { signal });
        if (res.status === 429) {
          // Throttled: honor Retry-After (seconds, default 10, cap 60) and keep polling.
          consecutiveNetErrors = 0;
          const ra = parseInt(res.headers.get("Retry-After"), 10);
          const waitSec = Math.min(60, Math.max(1, Number.isFinite(ra) ? ra : 10));
          if (loadingStageEl) loadingStageEl.textContent = `Server busy, retrying in ${waitSec}s…`;
          activePollTimer = setTimeout(tick, waitSec * 1000);
          return;
        }
        const data = await res.json();
        consecutiveNetErrors = 0;

        if (!res.ok) {
          showError(data.error || "Error checking analysis status.");
          return;
        }

        updateProgressUI(data.current_stage || "Processing…", data.progress_pct || 20);

        if (data.status === "COMPLETED") {
          stopPolling();
          renderResults(data);
          return;
        }
        if (data.status === "FAILED") {
          showError(data.error_message || "Analysis pipeline failed. Check your sequence/variant and try again.");
          return;
        }

        activePollTimer = setTimeout(tick, nextDelay());
      } catch (err) {
        if (signal.aborted) return;
        consecutiveNetErrors += 1;
        if (consecutiveNetErrors >= 4) {
          showError("Network connection interrupted while polling status.");
          return;
        }
        activePollTimer = setTimeout(tick, 2500 * consecutiveNetErrors);
      }
    }

    tick();
  }

  // ---------------------------------------------------------------------------
  // Master Dossier Renderer
  // ---------------------------------------------------------------------------
  function renderResults(data) {
    currentProjectData = data;
    loadingSec?.classList.add("hidden");
    uploadSec?.classList.add("hidden");
    resultSec?.classList.remove("hidden");
    if (launchBtn) launchBtn.disabled = false;

    // Update browser URL cleanly to shareable permalink
    const targetPath = `/projects/${encodeURIComponent(data.id)}/`;
    if (window.location.pathname !== targetPath) {
      window.history.pushState({ projectId: data.id }, "", targetPath);
    }

    const dossier = data.report?.data || {};
    const prov = data.provenance || {};

    // Header metadata
    document.getElementById("res-title").textContent = data.title || data.organism || "Analysis Dossier";
    document.getElementById("res-organism-badge").textContent = `🔬 ${data.organism || "Unknown Organism"}`;
    document.getElementById("res-id").textContent = `ID: ${data.id}`;

    const geneBadge = document.getElementById("res-gene-badge");
    if (data.gene_symbol) {
      geneBadge.textContent = data.gene_symbol;
      geneBadge.classList.remove("hidden");
    } else {
      geneBadge.classList.add("hidden");
    }

    const structBadge = document.getElementById("res-struct-badge");
    if (data.structure_source && data.structure_source !== "Unavailable") {
      structBadge.textContent = `🧊 ${data.structure_source}`;
      structBadge.classList.remove("hidden");
    } else {
      structBadge.classList.add("hidden");
    }

    const upWrap = document.getElementById("res-uniprot-link-wrap");
    upWrap.innerHTML = data.uniprot_id
      ? `UniProt: <a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(data.uniprot_id)}" target="_blank" rel="noopener noreferrer" class="text-sky-400 hover:underline">${escapeHtml(data.uniprot_id)}</a>`
      : "";

    const ensWrap = document.getElementById("res-ensembl-link-wrap");
    ensWrap.innerHTML = data.ensembl_id
      ? `Ensembl: <a href="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${encodeURIComponent(data.ensembl_id)}" target="_blank" rel="noopener noreferrer" class="text-emerald-400 hover:underline">${escapeHtml(data.ensembl_id)}</a>`
      : "";

    // Share toggle button (owner only)
    const shareBtn = document.getElementById("share-toggle-btn");
    if (shareBtn) {
      if (data.can_modify) {
        shareBtn.classList.remove("hidden");
        updateShareButton(shareBtn, Boolean(data.is_public));
      } else {
        shareBtn.classList.add("hidden");
      }
    }

    renderKPIStrip(data, dossier);
    renderNarrativePanel(data, dossier, prov);
    renderDomainTrack(dossier);
    renderVariantsAndAlphaGenomePanel(dossier);
    renderFunctionAndQuickGOPanel(dossier);
    renderHPAPanel(dossier);
    renderStringAndBiophysicsPanel(dossier);
    renderExportPanel(data);

    // Prepare 3D structure (defer WebGL init until structure tab is visible to prevent 0x0 canvas)
    const structPanel = document.getElementById("panel-structure");
    const dlLink = document.getElementById("mol-pdb-dl");
    if (dlLink) dlLink.href = `/api/projects/${encodeURIComponent(data.id)}/export/pdb/`;
    if (structPanel && !structPanel.hasAttribute("hidden")) {
      render3DStructure(data);
      pending3DRender = false;
    } else {
      pending3DRender = true;
    }

    // Default to Overview tab cleanly
    const overviewTab = document.getElementById("tab-overview");
    if (overviewTab) selectTab(overviewTab, false);
  }

  function updateShareButton(btn, isPublic) {
    btn.textContent = isPublic ? "🌐 Public Link On" : "🔒 Private";
    btn.classList.toggle("border-emerald-500/50", isPublic);
    btn.classList.toggle("text-emerald-300", isPublic);
  }

  document.getElementById("share-toggle-btn")?.addEventListener("click", async () => {
    if (!currentProjectData) return;
    const nextState = !currentProjectData.is_public;
    const res = await fetch(`/api/projects/${encodeURIComponent(currentProjectData.id)}/`, {
      method: "PATCH",
      headers: {
        "Content-Type": "application/json",
        "X-CSRFToken": csrfToken,
      },
      body: JSON.stringify({ is_public: nextState }),
    });
    if (res.ok) {
      currentProjectData.is_public = nextState;
      updateShareButton(document.getElementById("share-toggle-btn"), nextState);
    }
  });

  document.getElementById("copy-link-btn")?.addEventListener("click", async () => {
    if (!currentProjectData) return;
    const url = `${window.location.origin}/projects/${encodeURIComponent(currentProjectData.id)}/`;
    await navigator.clipboard.writeText(url);
    const btn = document.getElementById("copy-link-btn");
    btn.textContent = "✅ Copied!";
    setTimeout(() => { btn.textContent = "🔗 Copy Permalink"; }, 1800);
  });

  // ---------------------------------------------------------------------------
  // KPI Strip
  // ---------------------------------------------------------------------------
  function renderKPIStrip(data, d) {
    const gCon = d.gnomad?.constraint || {};
    const clin = d.clinical || {};
    const vep = d.vep || {};
    const struct = d.structure || {};
    const muts = d.mutations || [];

    const cards = [
      {
        label: "Organism",
        value: data.organism || "Unknown",
        sub: d.taxon_id ? `TaxID ${d.taxon_id}` : d.strategy_used || "",
        color: "text-emerald-300",
      },
      {
        label: "Gene / Constraint",
        value: data.gene_symbol || "-",
        sub: gCon.loeuf != null ? `LOEUF ${gCon.loeuf} · pLI ${gCon.pli ?? "-"}` : data.uniprot_id || "-",
        color: "text-sky-300",
      },
      {
        label: "ClinVar",
        value: clin.status === "ok" ? clin.significance : "Not Listed",
        sub: clin.status === "ok" ? `${"★".repeat(clin.stars || 0)}${"☆".repeat(4 - (clin.stars || 0))}` : "No ClinVar match",
        color: String(clin.significance || "").toLowerCase().includes("pathogenic") ? "text-rose-300" : "text-slate-200",
      },
      {
        label: "AlphaMissense",
        value: vep.alphamissense_score != null ? String(vep.alphamissense_score) : "-",
        sub: vep.alphamissense_class ? vep.alphamissense_class.replace(/_/g, " ") : (vep.most_severe_consequence || "N/A").replace(/_/g, " "),
        color: vep.alphamissense_score >= 0.564 ? "text-rose-300" : "text-cyan-300",
      },
      {
        label: "3D Confidence",
        value: struct.mean_plddt != null ? `${struct.mean_plddt} pLDDT` : (struct.resolution ? `${struct.resolution} Å` : "-"),
        sub: struct.source || "No structure",
        color: "text-purple-300",
      },
      {
        label: "Detected Variants",
        value: String(muts.length || (d.vcf_vep_summary?.length || 0)),
        sub: muts[0]?.hgvs_p || (d.alignment?.identity_pct != null ? `${d.alignment.identity_pct}% ref ID` : data.input_type),
        color: muts.length > 0 ? "text-amber-300" : "text-slate-200",
      },
    ];

    document.getElementById("kpi-strip").innerHTML = cards
      .map(
        (c) => `
      <div class="bg-slate-900 border border-slate-800 rounded-xl p-3.5">
        <div class="text-[11px] uppercase tracking-wider text-slate-500 font-semibold">${escapeHtml(c.label)}</div>
        <div class="text-sm font-bold ${c.color} mt-1 truncate" title="${escapeHtml(c.value)}">${escapeHtml(c.value)}</div>
        <div class="text-[11px] text-slate-400 mt-0.5 truncate" title="${escapeHtml(c.sub)}">${escapeHtml(c.sub)}</div>
      </div>`
      )
      .join("");
  }

  // ---------------------------------------------------------------------------
  // Tab 1: Overview & Dual-Mode Narrative
  // ---------------------------------------------------------------------------
  function extractAndCleanPubMed(text) {
    if (!text) return { text: "", pmids: [] };
    const pmids = [];
    const seen = new Set();
    const idRe = /PubMed:(\d+)/g;
    let m;
    while ((m = idRe.exec(text)) !== null) {
      if (!seen.has(m[1])) {
        seen.add(m[1]);
        pmids.push(m[1]);
      }
    }
    const cleaned = text
      .replace(/\s*\((?:(?:PubMed:\d+|By similarity|Probable|Potential)(?:,\s*|;\s*)?)+\)/g, (grp) =>
        grp.includes("PubMed:") ? "" : grp
      )
      .replace(/\s+([.,;:])/g, "$1");
    return { text: cleaned, pmids };
  }

  function collectUniquePmids(d, extraPmids = []) {
    const out = [];
    const seen = new Set();
    const add = (id) => {
      const clean = String(id || "").trim();
      if (/^\d+$/.test(clean) && !seen.has(clean)) {
        seen.add(clean);
        out.push(clean);
      }
    };
    (d?.functional?.pubmed_ids || []).forEach(add);
    extraPmids.forEach(add);
    return out;
  }

  function renderPubMedReferencesHtml(pmids, openByDefault = false) {
    if (!pmids.length) return "";
    return `
      <details class="bg-slate-950/70 border border-slate-800 rounded-xl p-4" ${openByDefault ? "open" : ""}>
        <summary class="cursor-pointer flex flex-wrap items-center justify-between gap-2 text-xs font-semibold text-sky-300 select-none">
          <span>📚 Literature References (${pmids.length} PubMed ${pmids.length === 1 ? "article" : "articles"})</span>
          <span class="text-[11px] font-normal text-slate-400">Click any PMID to view on NCBI PubMed</span>
        </summary>
        <div class="flex flex-wrap gap-1.5 mt-3 pt-3 border-t border-slate-800/80">
          ${pmids
            .map(
              (pmid, idx) =>
                `<a href="${safeUrl(`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`)}" target="_blank" rel="noopener noreferrer" class="inline-flex items-center gap-1 px-2.5 py-1 rounded-md bg-slate-900 hover:bg-slate-800 border border-slate-700/80 hover:border-sky-500/50 text-[11px] font-mono text-slate-300 hover:text-sky-300 transition" title="Open PubMed article PMID ${escapeHtml(pmid)}">[${idx + 1}] PMID:${escapeHtml(pmid)} ↗</a>`
            )
            .join("")}
        </div>
      </details>`;
  }

  function renderNarrativePanel(data, d, prov) {
    const rep = data.report || {};
    const target = document.getElementById("res-narrative");
    const rawMdText =
      narrativeMode === "technical"
        ? rep.narrative_technical || rep.text || ""
        : rep.narrative_plain || rep.text || "";
    const cleanedNar = extractAndCleanPubMed(rawMdText);
    safeSetMarkdown(target, cleanedNar.text || "No narrative summary was generated for this analysis.");

    const badgesEl = document.getElementById("provenance-badges");
    const sources = prov.sources_consulted || [];
    badgesEl.innerHTML = [
      ...sources.map(
        (s) => `<span class="px-2 py-0.5 rounded-full bg-slate-800 border border-slate-700 text-slate-300">${escapeHtml(s)}</span>`
      ),
      prov.elapsed_seconds != null
        ? `<span class="px-2 py-0.5 rounded-full bg-emerald-950/60 border border-emerald-500/30 text-emerald-300 font-mono">${escapeHtml(prov.elapsed_seconds)}s</span>`
        : "",
      prov.cache_hit
        ? `<span class="px-2 py-0.5 rounded-full bg-sky-950/70 border border-sky-500/40 text-sky-300">⚡ Cached</span>`
        : "",
    ].join("");

    // Quick summary highlight cards under narrative
    const hl = document.getElementById("overview-highlights");
    const ag = d.alphagenome || {};
    const agLinks = ag.links || {};
    const avi = ag.avi_scores || {};
    const hpa = d.hpa || {};
    const blocks = [];

    if (ag.status === "grch38_required") {
      blocks.push(`
        <div class="bg-amber-950/30 border border-amber-500/40 rounded-xl p-4 space-y-1.5">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <span class="text-xs font-bold uppercase tracking-wider text-amber-300">⚠️ AlphaGenome Requires GRCh38</span>
          </div>
          <p class="text-xs text-amber-100/90">${escapeHtml(ag.message || "AlphaGenome regulatory predictions and Atlas deep-links are only supported for GRCh38 (hg38) coordinates.")}</p>
        </div>`);
    } else if (agLinks.atlas_variant_url || agLinks.atlas_gene_url) {
      const mainLink = agLinks.atlas_variant_url || agLinks.atlas_gene_url;
      const hasLiveAvi = avi.phred_score != null;
      blocks.push(`
        <div class="bg-fuchsia-950/25 border border-fuchsia-500/30 rounded-xl p-4 space-y-2.5">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <span class="text-xs font-bold uppercase tracking-wider text-fuchsia-300">✨ AlphaGenome Regulatory Atlas</span>
            <span class="text-[10px] px-2 py-0.5 rounded bg-fuchsia-900/60 text-fuchsia-200">Research Use Only</span>
          </div>
          ${
            hasLiveAvi
              ? `<div class="flex flex-wrap items-center gap-2 text-xs">
                   <span class="px-2 py-0.5 rounded-md bg-fuchsia-900/50 border border-fuchsia-500/40 font-mono font-bold text-fuchsia-200">AVI Phred ${escapeHtml(avi.phred_score)}</span>
                   ${avi.top_percentile != null ? `<span class="px-2 py-0.5 rounded-md bg-slate-900 border border-slate-700 font-mono text-sky-300">${escapeHtml(formatTopPercentile(avi.top_percentile))}</span>` : ""}
                   ${avi.top_modality ? `<span class="text-slate-300">Top signal: <strong class="text-white">${escapeHtml(avi.top_modality)}</strong></span>` : ""}
                 </div>`
              : `<p class="text-xs text-slate-300">Inspect predicted RNA-seq, DNase chromatin accessibility, ChIP-TF, and splice-junction effects across human tissues.</p>`
          }
          <div class="flex flex-wrap items-center gap-3">
            <a href="${safeUrl(mainLink)}" target="_blank" rel="noopener noreferrer"
               class="inline-flex items-center gap-1.5 text-xs font-semibold text-fuchsia-300 hover:text-fuchsia-200 underline">
              Open in AlphaGenome Atlas ↗
            </a>
            ${hasLiveAvi ? `<span class="text-[11px] text-slate-400">See all ${escapeHtml(avi.modality_count || 18)} modalities in Variants &amp; AlphaGenome tab</span>` : ""}
          </div>
        </div>`);
    }

    if (hpa.status === "ok") {
      blocks.push(`
        <div class="bg-emerald-950/25 border border-emerald-500/30 rounded-xl p-4 space-y-2">
          <div class="text-xs font-bold uppercase tracking-wider text-emerald-300">🫀 Human Protein Atlas Snapshot</div>
          <p class="text-xs text-slate-300">
            <strong>Subcellular:</strong> ${escapeHtml((hpa.subcellular_main || []).join(", ") || "Not mapped")}<br>
            <strong>Tissue Specificity:</strong> ${escapeHtml(hpa.rna_tissue_specificity || "N/A")} (${escapeHtml(hpa.ihc_detected_count)}/${escapeHtml(hpa.ihc_total_tissues)} tissues IHC+)
          </p>
          <a href="${safeUrl(hpa.portal_url)}" target="_blank" rel="noopener noreferrer"
             class="inline-flex items-center gap-1.5 text-xs font-semibold text-emerald-300 hover:text-emerald-200 underline">
            Open in Human Protein Atlas ↗
          </a>
        </div>`);
    }

    const overviewPmids = collectUniquePmids(d, cleanedNar.pmids);
    const refsBlock = overviewPmids.length
      ? `<div class="md:col-span-2">${renderPubMedReferencesHtml(overviewPmids, false)}</div>`
      : "";

    hl.innerHTML = blocks.join("") + refsBlock;
  }

  document.getElementById("narrative-plain-btn")?.addEventListener("click", () => {
    narrativeMode = "plain";
    document.getElementById("narrative-plain-btn").className = "px-3 py-1.5 rounded-md text-xs font-semibold bg-sky-600 text-white transition";
    document.getElementById("narrative-tech-btn").className = "px-3 py-1.5 rounded-md text-xs font-semibold text-slate-400 hover:text-white transition";
    if (currentProjectData) renderNarrativePanel(currentProjectData, currentProjectData.report?.data || {}, currentProjectData.provenance || {});
  });

  document.getElementById("narrative-tech-btn")?.addEventListener("click", () => {
    narrativeMode = "technical";
    document.getElementById("narrative-tech-btn").className = "px-3 py-1.5 rounded-md text-xs font-semibold bg-sky-600 text-white transition";
    document.getElementById("narrative-plain-btn").className = "px-3 py-1.5 rounded-md text-xs font-semibold text-slate-400 hover:text-white transition";
    if (currentProjectData) renderNarrativePanel(currentProjectData, currentProjectData.report?.data || {}, currentProjectData.provenance || {});
  });

  // ---------------------------------------------------------------------------
  // Tab 2: 1D SVG Domain & Mutation Track + Dark-Mode 3Dmol.js Viewer
  // ---------------------------------------------------------------------------
  const DOMAIN_COLORS = ["#0284c7", "#059669", "#7c3aed", "#d97706", "#0891b2", "#4f46e5"];

  function renderDomainTrack(d) {
    const container = document.getElementById("domain-track-container");
    const ipr = d.interpro || {};
    const domains = (ipr.domains || []).slice(0, 10);
    const mutations = d.mutations || [];
    const seqLen =
      Number(ipr.protein_length) ||
      Number(d.protein_profile?.length_aa) ||
      Number(d.functional?.length) ||
      Math.max(100, ...domains.map((x) => Number(x.end) || 0), ...mutations.map((m) => Number(m.position) || 0));

    const width = 820;
    const padX = 36;
    const trackW = width - padX * 2;
    const backboneY = 66;
    const scaleX = (pos) => padX + (Math.min(Math.max(Number(pos) || 1, 1), seqLen) / seqLen) * trackW;

    let svgParts = [
      `<svg viewBox="0 0 ${width} 125" class="w-full min-w-[540px] h-32 select-none" role="img" aria-label="1D protein domain architecture and mutation positions">`,
      `<line x1="${padX}" y1="${backboneY}" x2="${padX + trackW}" y2="${backboneY}" stroke="#334155" stroke-width="8" stroke-linecap="round" />`,
      `<text x="${padX}" y="96" fill="#64748b" font-size="10" font-family="monospace">1 aa</text>`,
      `<text x="${padX + trackW}" y="96" text-anchor="end" fill="#64748b" font-size="10" font-family="monospace">${Number(seqLen)} aa</text>`,
    ];

    // Prefer non-overlapping primary domain/site bars on the SVG track (all domains remain clickable chips below)
    const primaryCandidates = domains.filter(
      (dom) => dom.type !== "family" && dom.type !== "homologous_superfamily"
    );
    const barPool = primaryCandidates.length ? primaryCandidates : domains.slice(0, 5);
    const placedBars = [];
    barPool.forEach((dom, i) => {
      const start = Number(dom.start) || 0;
      const end = Number(dom.end) || 0;
      const overlaps = placedBars.some((p) => start <= p.end - 5 && end >= p.start + 5);
      if (overlaps) return;
      placedBars.push({ start, end });
      const x1 = scaleX(start);
      const x2 = Math.max(x1 + 10, scaleX(end));
      const color = DOMAIN_COLORS[i % DOMAIN_COLORS.length];
      const domName = String(dom.name || "");
      const maxChars = Math.max(6, Math.floor((x2 - x1) / 6.2));
      const label = domName.length > maxChars ? `${domName.slice(0, maxChars - 1)}…` : domName;
      const yOffset = backboneY - 10;
      svgParts.push(`
        <g class="cursor-pointer domain-bar-group" data-start="${start}" data-end="${end}" data-name="${escapeHtml(domName)}">
          <title>${escapeHtml(domName)} (${escapeHtml(dom.accession)}: ${start}-${end}). Click to highlight in 3D</title>
          <rect x="${x1.toFixed(1)}" y="${yOffset}" width="${(x2 - x1).toFixed(1)}" height="20" rx="5" fill="${color}" fill-opacity="0.92" stroke="#e2e8f0" stroke-opacity="0.3" />
          ${x2 - x1 > 52 ? `<text x="${((x1 + x2) / 2).toFixed(1)}" y="${yOffset + 13.5}" text-anchor="middle" fill="#ffffff" font-size="9.5" font-weight="600">${escapeHtml(label)}</text>` : ""}
        </g>`);
    });

    // Mutation lollipop pins
    mutations.forEach((m) => {
      const pos = Number(m.position);
      if (!Number.isFinite(pos) || pos <= 0) return;
      const mx = scaleX(pos);
      const tag = m.short_p || m.hgvs_p || `pos ${pos}`;
      svgParts.push(`
        <g class="cursor-pointer mutation-pin-group" data-pos="${pos}">
          <title>Mutation ${escapeHtml(tag)}. Click to zoom in 3D</title>
          <line x1="${mx.toFixed(1)}" y1="24" x2="${mx.toFixed(1)}" y2="${backboneY - 6}" stroke="#f43f5e" stroke-width="2" />
          <circle cx="${mx.toFixed(1)}" cy="22" r="6" fill="#f43f5e" stroke="#fff" stroke-width="1.5" />
          <text x="${mx.toFixed(1)}" y="12" text-anchor="middle" fill="#fda4af" font-size="10" font-family="monospace" font-weight="700">${escapeHtml(tag)}</text>
        </g>`);
    });

    svgParts.push("</svg>");

    // Interactive legend pills beneath SVG
    const pills = domains
      .map((dom, i) => {
        const start = Number(dom.start) || 0;
        const end = Number(dom.end) || 0;
        return `
        <button type="button" data-start="${start}" data-end="${end}"
                class="domain-pill inline-flex items-center gap-1.5 px-2.5 py-1 rounded-md bg-slate-900 border border-slate-800 hover:border-sky-500 text-xs text-slate-300 transition">
          <span class="w-2.5 h-2.5 rounded-sm" style="background:${DOMAIN_COLORS[i % DOMAIN_COLORS.length]}"></span>
          <span>${escapeHtml(dom.name)}</span>
          <span class="font-mono text-[10px] text-slate-500">${start}-${end}</span>
        </button>`;
      })
      .join("");

    container.innerHTML =
      svgParts.join("") +
      (pills
        ? `<div class="flex flex-wrap gap-1.5 mt-2">${pills}</div>`
        : `<p class="text-xs text-slate-500 mt-1">No InterPro domain annotations mapped for this sequence.</p>`);

    // Wire 1D -> 3D highlight sync
    container.querySelectorAll(".domain-bar-group, .domain-pill").forEach((el) => {
      el.addEventListener("click", () => {
        highlightRangeIn3D(Number(el.dataset.start), Number(el.dataset.end));
      });
    });
    container.querySelectorAll(".mutation-pin-group").forEach((el) => {
      el.addEventListener("click", () => {
        zoomMutationIn3D(Number(el.dataset.pos));
      });
    });
  }

  function plddtColorFn(atom, scale) {
    const b = scale === 1.0 && atom.b <= 1.05 ? atom.b * 100.0 : atom.b;
    if (b >= 90) return "#0053D6";
    if (b >= 70) return "#65CBF3";
    if (b >= 50) return "#FFDB13";
    return "#FF7D45";
  }

  function bfactorColorFn(atom) {
    const b = Number(atom.b) || 0;
    if (b <= 25) return "#38bdf8";
    if (b <= 50) return "#34d399";
    if (b <= 75) return "#fbbf24";
    return "#fb7185";
  }

  function apply3DStyle() {
    if (!viewer || !currentProjectData?.pdb_data) return;
    const colorSelect = document.getElementById("mol-color-select");
    const colorMode = colorSelect?.value || "plddt";
    const styleMode = document.getElementById("mol-style-select")?.value || "cartoon";
    const d = currentProjectData.report?.data || {};
    const struct = d.structure || {};
    const predicted = isPredictedStructure(struct);
    const plddtScale = struct.plddt_scale || 100.0;

    document.getElementById("plddt-legend")?.classList.toggle("hidden", !predicted || colorMode !== "plddt");
    document.getElementById("bfactor-legend")?.classList.toggle("hidden", predicted || colorMode !== "plddt");

    let colorSpec;
    if (colorMode === "plddt") {
      colorSpec = predicted
        ? { colorfunc: (atom) => plddtColorFn(atom, plddtScale) }
        : { colorfunc: (atom) => bfactorColorFn(atom) };
    } else if (colorMode === "ss") {
      colorSpec = { colorscheme: "ssJmol" };
    } else if (colorMode === "hydrophobicity") {
      colorSpec = {
        colorfunc: (atom) => {
          const hydro = { ALA: 1, VAL: 1, ILE: 1, LEU: 1, MET: 1, PHE: 1, TRP: 1, PRO: 1 };
          const charged = { ARG: 1, LYS: 1, ASP: 1, GLU: 1 };
          if (hydro[atom.resn]) return "#f59e0b";
          if (charged[atom.resn]) return "#38bdf8";
          return "#94a3b8";
        },
      };
    } else {
      colorSpec = { color: "spectrum" };
    }

    viewer.removeAllSurfaces();
    viewer.removeAllLabels();
    viewer.setStyle({}, {});

    if (styleMode === "cartoon") {
      viewer.setStyle({}, { cartoon: colorSpec });
    } else if (styleMode === "surface") {
      viewer.setStyle({}, { cartoon: colorSpec });
      viewer.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: 0.35, color: "#94a3b8" });
    } else if (styleMode === "stick") {
      viewer.setStyle({}, { stick: { ...colorSpec, radius: 0.18 } });
    } else if (styleMode === "sphere") {
      viewer.setStyle({}, { sphere: colorSpec });
    }

    // Highlight mutated residue(s) in crimson sticks + spheres + label
    const muts = d.mutations || [];
    const mutPositions = muts.map((m) => m.position).filter(Boolean);
    if (mutPositions.length) {
      viewer.addStyle({ resi: mutPositions }, { stick: { color: "#f43f5e", radius: 0.28 }, sphere: { color: "#f43f5e", scale: 0.38 } });
      muts.slice(0, 5).forEach((m) => {
        if (!m.position) return;
        viewer.addLabel(m.short_p || m.hgvs_p || `Res ${m.position}`, {
          position: undefined,
          backgroundColor: "#be123c",
          fontColor: "#ffffff",
          fontSize: 12,
          borderRadius: 4,
          inFront: true,
        }, { resi: m.position, atom: "CA" });
      });
    }

    viewer.render();
  }

  function highlightRangeIn3D(start, end) {
    if (!viewer || !start || !end) return;
    apply3DStyle();
    const resiList = [];
    for (let r = start; r <= end && resiList.length < 600; r += 1) resiList.push(r);
    viewer.addStyle({ resi: resiList }, { cartoon: { color: "#10b981" } });
    viewer.zoomTo({ resi: resiList }, 450);
    viewer.render();
  }

  function zoomMutationIn3D(pos) {
    if (!viewer || !pos) return;
    apply3DStyle();
    viewer.addStyle({ resi: pos, within: { distance: 5, sel: { resi: pos } } }, { stick: { color: "#fbbf24", radius: 0.14 } });
    viewer.addStyle({ resi: pos }, { stick: { color: "#f43f5e", radius: 0.3 }, sphere: { color: "#f43f5e", scale: 0.42 } });
    viewer.zoomTo({ resi: pos }, 500);
    viewer.render();
  }

  function render3DStructure(data) {
    const viewerEl = document.getElementById("molecule-viewer");
    const emptyEl = document.getElementById("molecule-empty");
    const noteEl = document.getElementById("structure-note");
    const zoomMutBtn = document.getElementById("mol-zoom-mut-btn");
    const colorSelect = document.getElementById("mol-color-select");
    const d = data.report?.data || {};
    const struct = d.structure || {};
    const predicted = isPredictedStructure(struct);
    const mutPositions = (d.mutations || []).map((m) => m.position).filter(Boolean);

    if (colorSelect) {
      const plddtOpt = colorSelect.querySelector('option[value="plddt"]');
      if (plddtOpt) {
        plddtOpt.textContent = predicted
          ? "pLDDT Confidence (AlphaFold)"
          : "Crystallographic B-factor (Experimental)";
      }
      if (!predicted && colorSelect.value === "plddt") {
        colorSelect.value = "ss";
      } else if (predicted && colorSelect.dataset.autoSwitched === "true") {
        colorSelect.value = "plddt";
      }
      colorSelect.dataset.autoSwitched = predicted ? "false" : "true";
    }

    if (noteEl) noteEl.textContent = struct.note || "";
    if (zoomMutBtn) zoomMutBtn.classList.toggle("hidden", mutPositions.length === 0 || !data.pdb_data);

    // Explicitly clear previous model when PDB is absent so stale proteins never linger!
    if (!data.pdb_data || typeof window.$3Dmol === "undefined") {
      if (viewer) {
        viewer.clear();
        viewer.render();
      }
      document.getElementById("plddt-legend")?.classList.add("hidden");
      document.getElementById("bfactor-legend")?.classList.add("hidden");
      viewerEl?.classList.add("hidden");
      emptyEl?.classList.remove("hidden");
      return;
    }

    emptyEl?.classList.add("hidden");
    viewerEl?.classList.remove("hidden");

    if (!viewer) {
      viewer = window.$3Dmol.createViewer(viewerEl, { backgroundColor: "#0b1120" });
    }
    viewer.clear();
    viewer.addModel(data.pdb_data, "pdb");
    apply3DStyle();
    viewer.resize();
    viewer.zoomTo();
    viewer.render();
  }

  document.getElementById("mol-color-select")?.addEventListener("change", apply3DStyle);
  document.getElementById("mol-style-select")?.addEventListener("change", apply3DStyle);
  document.getElementById("mol-reset-btn")?.addEventListener("click", () => {
    if (!viewer) return;
    isSpinning = false;
    viewer.spin(false);
    apply3DStyle();
    viewer.zoomTo();
    viewer.render();
  });
  document.getElementById("mol-spin-btn")?.addEventListener("click", () => {
    if (!viewer) return;
    isSpinning = !isSpinning;
    viewer.spin(isSpinning ? "y" : false);
  });
  document.getElementById("mol-zoom-mut-btn")?.addEventListener("click", () => {
    const firstPos = currentProjectData?.report?.data?.mutations?.[0]?.position;
    if (firstPos) zoomMutationIn3D(firstPos);
  });
  document.getElementById("mol-png-btn")?.addEventListener("click", () => {
    if (!viewer) return;
    const dataUri = viewer.pngURI();
    const a = document.createElement("a");
    a.href = dataUri;
    a.download = `generosetta_${currentProjectData?.gene_symbol || "structure"}.png`;
    a.click();
  });

  // ---------------------------------------------------------------------------
  // Tab 3: Variants, Clinical/VEP, Biophysics & AlphaGenome
  // ---------------------------------------------------------------------------
  function renderAviModalitiesHtml(avi) {
    if (!avi || avi.phred_score == null) return "";
    const modalities = Array.isArray(avi.modalities) ? avi.modalities : [];
    const activeMods = modalities.filter((m) => (m.abs_score || 0) > 0);
    const zeroMods = modalities.filter((m) => (m.abs_score || 0) === 0);
    const maxAbs = Math.max(0.0001, ...activeMods.map((m) => m.abs_score || 0));

    const phred = Number(avi.phred_score);
    const phredColor =
      phred >= 20 ? "text-fuchsia-300" : phred >= 13 ? "text-amber-300" : phred >= 10 ? "text-sky-300" : "text-slate-200";

    const categoryBadge = (cat) => {
      const c = String(cat || "");
      if (c.includes("Protein")) return "bg-rose-950/70 text-rose-200 border-rose-500/35";
      if (c.includes("Conservation")) return "bg-amber-950/70 text-amber-200 border-amber-500/35";
      if (c.includes("Splicing")) return "bg-fuchsia-950/70 text-fuchsia-200 border-fuchsia-500/35";
      if (c.includes("Chromatin") || c.includes("Histone") || c.includes("3D")) return "bg-cyan-950/70 text-cyan-200 border-cyan-500/35";
      return "bg-sky-950/70 text-sky-200 border-sky-500/35";
    };

    const activeRowsHtml = activeMods
      .map((m, idx) => {
        const pctWidth = Math.max(3, Math.min(100, Math.round(((m.abs_score || 0) / maxAbs) * 100)));
        const barGradient =
          idx === 0
            ? "from-fuchsia-500 to-cyan-400"
            : idx < 3
            ? "from-sky-500 to-cyan-400"
            : "from-slate-500 to-sky-500";
        const signed = `${Number(m.score) >= 0 ? "+" : ""}${Number(m.score).toFixed(4)}`;
        return `
          <div class="space-y-1" title="${escapeHtml(m.description || m.name)}">
            <div class="flex flex-wrap items-center justify-between gap-2 text-xs">
              <div class="flex items-center gap-2 min-w-0">
                <span class="font-semibold text-slate-100">${escapeHtml(m.name)}</span>
                <span class="text-[10px] px-1.5 py-0.5 rounded border ${categoryBadge(m.category)}">${escapeHtml(m.category)}</span>
              </div>
              <div class="font-mono tabular-nums text-[11px] flex items-center gap-2 shrink-0">
                <span class="text-slate-200 font-semibold">${escapeHtml(signed)}</span>
                <span class="text-slate-500 w-12 text-right">${escapeHtml(Number(m.share_pct || 0).toFixed(1))}%</span>
              </div>
            </div>
            <div class="w-full h-2 rounded-full bg-slate-900 overflow-hidden border border-slate-800/80">
              <div class="h-full rounded-full bg-gradient-to-r ${barGradient}" style="width: ${pctWidth}%"></div>
            </div>
          </div>`;
      })
      .join("");

    const zeroChipsHtml = zeroMods.length
      ? `
        <div class="pt-2 border-t border-slate-800/80">
          <div class="text-[11px] text-slate-500 mb-1.5">Zero-weight modalities (${zeroMods.length} / ${modalities.length}):</div>
          <div class="flex flex-wrap gap-1.5">
            ${zeroMods
              .map(
                (m) =>
                  `<span class="text-[11px] px-2 py-0.5 rounded-md bg-slate-900/80 border border-slate-800 text-slate-500 font-mono" title="${escapeHtml(m.description || m.name)}">${escapeHtml(m.name)}: 0.0000</span>`
              )
              .join("")}
          </div>
        </div>`
      : "";

    return `
      <div class="space-y-4">
        <div class="grid grid-cols-2 lg:grid-cols-4 gap-3">
          <div class="bg-slate-950/85 border border-fuchsia-500/30 rounded-xl p-3.5">
            <div class="text-[10px] uppercase tracking-wider text-slate-400 font-semibold">AVI Phred Score</div>
            <div class="text-2xl font-extrabold font-mono tabular-nums ${phredColor} mt-0.5">${escapeHtml(avi.phred_score)}</div>
            <div class="text-[11px] text-slate-400 mt-0.5">${escapeHtml(avi.impact_tier || "Predicted Molecular Impact")}</div>
          </div>
          <div class="bg-slate-950/85 border border-slate-800 rounded-xl p-3.5">
            <div class="text-[10px] uppercase tracking-wider text-slate-400 font-semibold">Genome-Wide Rank</div>
            <div class="text-2xl font-extrabold font-mono tabular-nums text-sky-300 mt-0.5">${avi.top_percentile != null ? escapeHtml(formatTopPercentile(avi.top_percentile)) : "-"}</div>
            <div class="text-[11px] text-slate-400 mt-0.5">CDF quantile: ${escapeHtml(avi.cdf_quantile ?? "-")}</div>
          </div>
          <div class="bg-slate-950/85 border border-slate-800 rounded-xl p-3.5">
            <div class="text-[10px] uppercase tracking-wider text-slate-400 font-semibold">Raw AVI Score</div>
            <div class="text-2xl font-extrabold font-mono tabular-nums text-white mt-0.5">${escapeHtml(avi.raw_score ?? "-")}</div>
            <div class="text-[11px] text-slate-400 mt-0.5">${escapeHtml(modalities.length || 18)} modalities evaluated</div>
          </div>
          <div class="bg-slate-950/85 border border-slate-800 rounded-xl p-3.5">
            <div class="text-[10px] uppercase tracking-wider text-slate-400 font-semibold">Dominant Signal</div>
            <div class="text-base font-bold text-emerald-300 mt-1 truncate" title="${escapeHtml(avi.top_modality || "")}">${escapeHtml(avi.top_modality || "-")}</div>
            <div class="text-[11px] text-slate-400 mt-0.5 truncate">${escapeHtml(avi.top_modality_category || "Molecular feature")}</div>
          </div>
        </div>

        ${
          modalities.length
            ? `<div class="bg-slate-950/80 border border-slate-800 rounded-xl p-4 space-y-3">
                 <div class="flex flex-wrap items-center justify-between gap-2">
                   <h4 class="text-xs font-bold uppercase tracking-wider text-fuchsia-200">${modalities.length}-Modality Feature Attribution Breakdown</h4>
                   <span class="text-[11px] text-slate-400">Hover any modality for biological mechanism</span>
                 </div>
                 <div class="space-y-2.5">${activeRowsHtml || '<p class="text-xs text-slate-500">All modality weights are zero for this variant.</p>'}</div>
                 ${zeroChipsHtml}
               </div>`
            : ""
        }
      </div>`;
  }

  function renderVariantsAndAlphaGenomePanel(d) {
    // 1. AlphaGenome Panel
    const agEl = document.getElementById("alphagenome-panel");
    const ag = d.alphagenome || {};
    const links = ag.links || {};
    if (ag.status === "grch38_required") {
      agEl.innerHTML = `
        <div class="bg-amber-950/35 border border-amber-500/40 rounded-xl p-4 space-y-1.5">
          <div class="text-xs font-bold uppercase tracking-wider text-amber-300">⚠️ AlphaGenome Requires GRCh38</div>
          <p class="text-xs text-amber-100/90 leading-relaxed">${escapeHtml(ag.message || "AlphaGenome regulatory predictions and Atlas deep-links are only supported for GRCh38 (hg38) coordinates.")}</p>
        </div>`;
    } else if (ag.status === "ok" || ag.status === "atlas_links_ready") {
      agEl.innerHTML = `
        <div class="bg-gradient-to-br from-fuchsia-950/35 to-slate-950 border border-fuchsia-500/35 rounded-xl p-5 space-y-4">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <div>
              <h3 class="text-base font-bold text-fuchsia-200">✨ AlphaGenome Regulatory &amp; Splicing Analysis</h3>
              <p class="text-xs text-slate-400 mt-0.5">
                ${ag.variant ? `Variant <code class="text-fuchsia-300">${escapeHtml(ag.variant)}</code>` : `Gene locus <code class="text-fuchsia-300">${escapeHtml(ag.gene || "")}</code>`}
                · Biosample filter: ${escapeHtml(ag.biosample_filter || "All")}
                · Mode: ${ag.mode === "live_api" ? "Live 18-Modality AVI gRPC + Atlas" : "AlphaGenome Atlas Deep-Links"}
              </p>
            </div>
            <span class="text-[11px] font-semibold px-2.5 py-1 rounded-full bg-fuchsia-900/60 border border-fuchsia-500/40 text-fuchsia-200">Research Use Only</span>
          </div>

          ${renderAviModalitiesHtml(ag.avi_scores)}

          <div class="flex flex-wrap gap-2.5">
            ${links.atlas_variant_url ? `<a href="${safeUrl(links.atlas_variant_url)}" target="_blank" rel="noopener noreferrer" class="px-3.5 py-2 rounded-lg bg-fuchsia-600 hover:bg-fuchsia-500 text-white text-xs font-semibold transition">Explore Variant in AlphaGenome Atlas ↗</a>` : ""}
            ${links.track_predictions_rna_url ? `<a href="${safeUrl(links.track_predictions_rna_url)}" target="_blank" rel="noopener noreferrer" class="px-3.5 py-2 rounded-lg bg-slate-800 hover:bg-slate-700 border border-fuchsia-500/40 text-fuchsia-200 text-xs font-semibold transition">Ref vs. Alt RNA-seq Tracks ↗</a>` : ""}
            ${links.track_predictions_splicing_url ? `<a href="${safeUrl(links.track_predictions_splicing_url)}" target="_blank" rel="noopener noreferrer" class="px-3.5 py-2 rounded-lg bg-slate-800 hover:bg-slate-700 border border-fuchsia-500/40 text-fuchsia-200 text-xs font-semibold transition">Splice Junction Sashimi Tracks ↗</a>` : ""}
            ${links.atlas_gene_url ? `<a href="${safeUrl(links.atlas_gene_url)}" target="_blank" rel="noopener noreferrer" class="px-3.5 py-2 rounded-lg bg-slate-800 hover:bg-slate-700 border border-slate-700 text-slate-200 text-xs font-semibold transition">Open Gene Locus in Atlas ↗</a>` : ""}
          </div>

          <p class="text-[11px] text-slate-400 border-t border-fuchsia-500/20 pt-2.5">${escapeHtml(ag.disclaimer || "")}</p>
        </div>`;
    } else {
      agEl.innerHTML = `
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 text-xs text-slate-400">
          <strong>AlphaGenome Regulatory Analysis</strong> applies to Human (GRCh38) genomic variants and loci. Submit a human variant (e.g. <code>chr17:7674220:C&gt;T</code>, <code>TP53 p.R248Q</code>, or VCF) to unlock live 18-modality AVI scores and AlphaGenome Atlas Ref vs. Alt deep-links.
        </div>`;
    }

    // 2. Clinical / Ensembl VEP / gnomAD Card
    const clinEl = document.getElementById("clinical-vep-panel");
    const vep = d.vep || {};
    const clin = d.clinical || {};
    const gnomad = d.gnomad || {};
    const gCon = gnomad.constraint || {};
    const gVar = gnomad.variant || {};
    const vcfList = d.vcf_vep_summary || [];

    const cardsHtml = [];
    if (vep.status === "ok" || clin.status === "ok" || gCon.status === "ok" || gVar.status === "error") {
      const gnomadAfText =
        gVar.status === "error"
          ? "gnomAD temporarily unavailable"
          : gVar.global_af_display || (gVar.status === "absent" ? "0 (Absent)" : "-");
      const gnomadRarityText =
        gVar.status === "error"
          ? gCon.interpretation || "Unavailable"
          : gVar.rarity || gCon.interpretation || "-";
      cardsHtml.push(`
        <div class="grid grid-cols-1 md:grid-cols-3 gap-4">
          <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 space-y-2">
            <h4 class="text-xs font-bold uppercase tracking-wider text-sky-300">Ensembl VEP &amp; AlphaMissense</h4>
            ${vep.status === "ok" ? `
              <dl class="text-xs space-y-1.5 text-slate-300">
                <div class="flex justify-between gap-2"><dt class="text-slate-500 shrink-0">Consequence</dt><dd class="font-mono text-amber-300 text-right">${escapeHtml(vep.most_severe_consequence)}</dd></div>
                <div class="flex justify-between gap-2"><dt class="text-slate-500 shrink-0">Transcript</dt><dd class="font-mono text-right">${escapeHtml(vep.transcript_id || "-")}</dd></div>
                <div class="flex justify-between gap-2"><dt class="text-slate-500 shrink-0">AlphaMissense</dt><dd class="font-semibold text-right">${vep.alphamissense_score != null ? `${escapeHtml(vep.alphamissense_score)} (${escapeHtml(vep.alphamissense_class)})` : "-"}</dd></div>
                <div class="flex justify-between gap-2"><dt class="text-slate-500 shrink-0">SIFT / PolyPhen</dt><dd class="text-right">${escapeHtml(vep.sift_prediction || "-")} / ${escapeHtml(vep.polyphen_prediction || "-")}</dd></div>
                <div class="flex justify-between items-start gap-2"><dt class="text-slate-500 shrink-0">HGVSc</dt><dd class="font-mono text-[11px] break-all text-right" title="${escapeHtml(vep.hgvsc || "")}">${escapeHtml(vep.hgvsc || "-")}</dd></div>
              </dl>` : `<p class="text-xs text-slate-500">No VEP genomic variant queried.</p>`}
          </div>

          <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 space-y-2">
            <h4 class="text-xs font-bold uppercase tracking-wider text-rose-300">NCBI ClinVar</h4>
            ${clin.status === "ok" ? `
              <dl class="text-xs space-y-1.5 text-slate-300">
                <div class="flex justify-between"><dt class="text-slate-500">Classification</dt><dd class="font-semibold text-rose-200">${escapeHtml(clin.significance)}</dd></div>
                <div class="flex justify-between"><dt class="text-slate-500">Review Stars</dt><dd class="text-amber-300">${"★".repeat(Math.min(4, Math.max(0, Number(clin.stars) || 0)))}${"☆".repeat(Math.max(0, 4 - (Number(clin.stars) || 0)))}</dd></div>
                <div class="flex justify-between"><dt class="text-slate-500">Condition</dt><dd class="text-right">${escapeHtml(clin.disease || "-")}</dd></div>
              </dl>
              <a href="${safeUrl(clin.url)}" target="_blank" rel="noopener noreferrer" class="inline-block text-xs text-sky-400 hover:underline pt-1">View ClinVar Record ↗</a>` : `<p class="text-xs text-slate-500">${escapeHtml(clin.significance || "No ClinVar variant queried.")}</p>`}
          </div>

          <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 space-y-2">
            <h4 class="text-xs font-bold uppercase tracking-wider text-emerald-300">gnomAD Constraint &amp; AF</h4>
            <dl class="text-xs space-y-1.5 text-slate-300">
              <div class="flex justify-between"><dt class="text-slate-500">Gene pLI</dt><dd class="font-mono">${escapeHtml(gCon.pli ?? "-")}</dd></div>
              <div class="flex justify-between"><dt class="text-slate-500">Gene LOEUF</dt><dd class="font-mono">${escapeHtml(gCon.loeuf ?? "-")}</dd></div>
              <div class="flex justify-between gap-2"><dt class="text-slate-500 shrink-0">Variant AF</dt><dd class="font-mono text-right ${gVar.status === "error" ? "text-amber-300" : ""}">${escapeHtml(gnomadAfText)}</dd></div>
              <div class="flex justify-between gap-2"><dt class="text-slate-500 shrink-0">Rarity</dt><dd class="text-right">${escapeHtml(gnomadRarityText)}</dd></div>
            </dl>
            ${gCon.url ? `<a href="${safeUrl(gCon.url)}" target="_blank" rel="noopener noreferrer" class="inline-block text-xs text-emerald-400 hover:underline pt-1">View in gnomAD ↗</a>` : ""}
          </div>
        </div>`);
    }

    if (vcfList.length > 1) {
      cardsHtml.push(`
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 overflow-x-auto">
          <h4 class="text-xs font-bold uppercase tracking-wider text-slate-300 mb-3">VCF Batch Callset Summary (${vcfList.length} Annotated Variants)</h4>
          <table class="w-full text-xs text-left">
            <thead class="text-slate-400 border-b border-slate-800">
              <tr><th class="py-2 pr-3">Variant</th><th class="py-2 pr-3">Gene</th><th class="py-2 pr-3">Consequence</th><th class="py-2 pr-3">AlphaMissense</th><th class="py-2">HGVSp</th></tr>
            </thead>
            <tbody class="divide-y divide-slate-800/60 font-mono">
              ${vcfList.map((v) => `
                <tr>
                  <td class="py-2 pr-3 text-sky-300">${escapeHtml(v.resolved_variant_str || v.input)}</td>
                  <td class="py-2 pr-3 text-white">${escapeHtml(v.gene_symbol || "-")}</td>
                  <td class="py-2 pr-3 text-amber-300">${escapeHtml(v.most_severe_consequence || "-")}</td>
                  <td class="py-2 pr-3">${v.alphamissense_score != null ? `${escapeHtml(v.alphamissense_score)} (${escapeHtml(v.alphamissense_class)})` : "-"}</td>
                  <td class="py-2 text-slate-400">${escapeHtml(v.hgvsp || "-")}</td>
                </tr>`).join("")}
            </tbody>
          </table>
        </div>`);
    }
    clinEl.innerHTML = cardsHtml.join("");

    // 3. Per-Mutation Biophysical & 3D Structural Burial Cards
    const mutEl = document.getElementById("mutations-biophysics-panel");
    const muts = d.mutations || [];
    if (muts.length) {
      mutEl.innerHTML = `
        <div class="space-y-3">
          <h3 class="text-sm font-bold text-sky-300 uppercase tracking-wider">Detected / Submitted Protein Substitutions (${muts.length})</h3>
          <div class="grid grid-cols-1 md:grid-cols-2 gap-4">
            ${muts.map((m) => {
              const bp = m.biophysics || {};
              const ctx = m.structure_context || {};
              const doms = m.overlapping_domains || [];
              return `
                <div class="bg-slate-950/80 border border-slate-800 rounded-xl p-4 space-y-3">
                  <div class="flex items-center justify-between">
                    <span class="font-mono font-bold text-rose-300 text-sm">${escapeHtml(m.hgvs_p || m.short_p || "Variant")}</span>
                    <span class="text-xs px-2 py-0.5 rounded bg-slate-800 text-slate-300">${escapeHtml(bp.grantham_tier || m.type)}</span>
                  </div>
                  ${bp.old_aa_name ? `
                  <div class="grid grid-cols-4 gap-2 text-center bg-slate-900/90 rounded-lg p-2.5 text-xs">
                    <div><div class="text-slate-500 text-[10px]">Mass Δ</div><div class="font-mono font-bold text-white">${bp.mass_delta != null ? `${Number(bp.mass_delta) > 0 ? "+" : ""}${Number(bp.mass_delta)} Da` : "-"}</div></div>
                    <div><div class="text-slate-500 text-[10px]">Charge Δ</div><div class="font-mono font-bold ${bp.charge_delta != null && Number(bp.charge_delta) !== 0 ? "text-amber-300" : "text-white"}">${bp.charge_delta != null ? `${Number(bp.charge_delta) > 0 ? "+" : ""}${Number(bp.charge_delta)}` : "-"}</div></div>
                    <div><div class="text-slate-500 text-[10px]">Hydro Δ</div><div class="font-mono font-bold text-sky-300">${bp.hydropathy_delta != null ? `${Number(bp.hydropathy_delta) > 0 ? "+" : ""}${Number(bp.hydropathy_delta)}` : "-"}</div></div>
                    <div><div class="text-slate-500 text-[10px]">BLOSUM62</div><div class="font-mono font-bold ${bp.blosum62 != null && Number(bp.blosum62) < 0 ? "text-rose-300" : "text-emerald-300"}">${bp.blosum62 != null ? escapeHtml(bp.blosum62) : "-"}</div></div>
                  </div>` : ""}
                  ${ctx.burial_class ? `
                  <div class="text-xs text-slate-300 bg-purple-950/30 border border-purple-500/30 rounded-lg p-2.5">
                    <strong>3D Context:</strong> ${escapeHtml(ctx.burial_class)} (${Number(ctx.ca_neighbors_10a) || 0} Cα neighbors within 10 Å) · ${
                      ctx.local_plddt == null
                        ? (ctx.local_bfactor != null
                            ? `Experimental B-factor <strong>${Number(ctx.local_bfactor).toFixed(1)} A^2</strong> (not pLDDT)`
                            : `Experimental PDB (not pLDDT)`)
                        : `Local pLDDT <strong>${Number(ctx.local_plddt)}</strong>`
                    }
                  </div>` : ""}
                  ${doms.length ? `<div class="text-xs text-emerald-300"><strong>Domain Overlap:</strong> ${doms.map((dm) => `${escapeHtml(dm.name)} (${escapeHtml(dm.accession)})`).join(", ")}</div>` : ""}
                  ${(bp.alerts || []).length ? `<ul class="text-xs text-amber-200/90 list-disc ml-4 space-y-1">${bp.alerts.map((a) => `<li>${escapeHtml(a)}</li>`).join("")}</ul>` : ""}
                </div>`;
            }).join("")}
          </div>
        </div>`;
    } else {
      mutEl.innerHTML = "";
    }

    // 4. Pairwise Alignment Diff Viewer
    const alignEl = document.getElementById("alignment-diff-panel");
    const align = d.alignment || {};
    if (align.status === "aligned" && (align.blocks || []).length) {
      const blocksHtml = align.blocks.map((b) => {
        const refChars = b.ref.split("");
        const qryChars = b.query.split("");
        const styledQry = qryChars
          .map((ch, idx) => {
            if (ch === "-" || refChars[idx] === "-") return `<span class="gr-diff-gap">${escapeHtml(ch)}</span>`;
            if (ch !== refChars[idx]) return `<span class="gr-diff-mismatch">${escapeHtml(ch)}</span>`;
            return escapeHtml(ch);
          })
          .join("");
        return `
          <div class="gr-align-block bg-slate-950 border border-slate-800/80 rounded-lg p-3 mb-2">
<span class="text-slate-500">REF ${String(b.ref_start ?? "").padStart(4)} </span><span class="text-slate-300">${escapeHtml(b.ref)}</span> <span class="text-slate-500">${b.ref_end ?? ""}</span>
<span class="text-slate-600">         </span><span class="text-emerald-500/80">${escapeHtml(b.match)}</span>
<span class="text-sky-400">QRY ${String(b.qry_start ?? "").padStart(4)} </span><span class="text-slate-100">${styledQry}</span> <span class="text-slate-500">${b.qry_end ?? ""}</span></div>`;
      }).join("");

      alignEl.innerHTML = `
        <div class="space-y-2">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <h3 class="text-sm font-bold text-sky-300 uppercase tracking-wider">Pairwise Alignment vs. Canonical Reference (BLOSUM62)</h3>
            <span class="text-xs font-mono text-slate-400">Identity: ${align.identity_pct}% · Query Cov: ${align.query_coverage_pct}% · Variants: ${align.mutation_count}</span>
          </div>
          ${blocksHtml}
        </div>`;
    } else {
      alignEl.innerHTML = "";
    }
  }

  // ---------------------------------------------------------------------------
  // Tab 4: UniProt Function & EMBL-EBI QuickGO Explorer
  // ---------------------------------------------------------------------------
  const GO_EVIDENCE_LEGEND = {
    IDA: { label: "Inferred from Direct Assay", tier: "Wet-Lab", detail: "Direct biochemical, enzymatic, or microscopy assay on the protein." },
    IMP: { label: "Inferred from Mutant Phenotype", tier: "Wet-Lab", detail: "Mutating or knocking out the gene altered this biological process." },
    IPI: { label: "Inferred from Physical Interaction", tier: "Wet-Lab", detail: "Direct binding shown via co-IP, pull-down, or yeast two-hybrid." },
    IGI: { label: "Inferred from Genetic Interaction", tier: "Wet-Lab", detail: "Functional link proven via double-mutant or epistatic genetics." },
    IEP: { label: "Inferred from Expression Pattern", tier: "Wet-Lab", detail: "Inferred from timing or location of mRNA/protein expression." },
    EXP: { label: "Inferred from Experiment", tier: "Wet-Lab", detail: "General direct wet-lab experimental observation." },
    HDA: { label: "High-Throughput Direct Assay", tier: "Wet-Lab", detail: "Large-scale experimental assay (e.g. proteomics or genome-wide screen)." },
    HMP: { label: "High-Throughput Mutant Phenotype", tier: "Wet-Lab", detail: "Genome-wide knockout or CRISPR phenotype screen." },
    TAS: { label: "Traceable Author Statement", tier: "Curated", detail: "Review or paper statement traced back to experimental literature." },
    IBA: { label: "Biological Aspect of Ancestor", tier: "Curated", detail: "Curated phylogenetic transfer across evolutionary family members." },
    ISS: { label: "Sequence / Structural Similarity", tier: "Curated", detail: "Curator-reviewed match to a characterized homolog." },
    IC: { label: "Inferred by Curator", tier: "Curated", detail: "Logical deduction by a GO biocurator from related annotations." },
    NAS: { label: "Non-traceable Author Statement", tier: "Curated", detail: "Published author statement without a direct cited experiment." },
    IEA: { label: "Electronic Annotation", tier: "Automated", detail: "Automated computational pipeline prediction (not manually reviewed)." },
  };

  function renderFunctionAndQuickGOPanel(d) {
    const upEl = document.getElementById("uniprot-function-panel");
    const func = d.functional || {};
    const sites = func.functional_sites || [];
    const diseases = func.diseases || [];
    const cleanedFn = extractAndCleanPubMed(func.function || "No functional description available.");
    const diseasePmids = [];
    const cleanedDiseases = diseases.map((dis) => {
      const res = extractAndCleanPubMed(dis.description || "");
      diseasePmids.push(...res.pmids);
      return { ...dis, description: res.text };
    });
    const allPmids = collectUniquePmids(d, [...cleanedFn.pmids, ...diseasePmids]);

    upEl.innerHTML = `
      <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-4">
        <div class="flex flex-wrap items-center justify-between gap-2">
          <h3 class="text-base font-bold text-sky-300">UniProtKB Functional Annotation ${func.reviewed ? '<span class="ml-2 text-[10px] px-2 py-0.5 rounded-full bg-amber-900/60 text-amber-200 border border-amber-500/40">Swiss-Prot Reviewed</span>' : ""}</h3>
          ${func.url ? `<a href="${safeUrl(func.url)}" target="_blank" rel="noopener noreferrer" class="text-xs text-sky-400 hover:underline">Open UniProt ${escapeHtml(func.uniprot_id || "")} ↗</a>` : ""}
        </div>
        <p class="text-sm text-slate-300 leading-relaxed">${escapeHtml(cleanedFn.text)}</p>
        ${(func.catalytic_activities || []).length ? `<div class="text-xs text-emerald-300"><strong>Catalytic Activity:</strong> ${escapeHtml(func.catalytic_activities.join(" · "))}</div>` : ""}
        ${sites.length ? `
          <div>
            <h4 class="text-xs font-semibold uppercase tracking-wider text-slate-400 mb-2">Annotated Active &amp; Binding Sites</h4>
            <div class="flex flex-wrap gap-2">
              ${sites.slice(0, 10).map((s) => {
                const sStart = Number(s.start) || 0;
                const sEnd = Number(s.end) || sStart;
                return `<span class="text-xs px-2.5 py-1 rounded-lg bg-slate-900 border border-slate-700 text-slate-200"><strong class="text-sky-300">${escapeHtml(s.type)}</strong> ${sStart}${sEnd !== sStart ? `-${sEnd}` : ""}: ${escapeHtml(s.description)}</span>`;
              }).join("")}
            </div>
          </div>` : ""}
        ${cleanedDiseases.length ? `
          <div>
            <h4 class="text-xs font-semibold uppercase tracking-wider text-slate-400 mb-2">UniProt Disease Associations</h4>
            <ul class="text-xs text-slate-300 space-y-1.5 list-disc ml-4">
              ${cleanedDiseases.map((dis) => `<li><strong class="text-rose-300">${escapeHtml(dis.name)}</strong>${dis.description ? `: ${escapeHtml(dis.description)}` : ""}</li>`).join("")}
            </ul>
          </div>` : ""}
        ${renderPubMedReferencesHtml(allPmids, false)}
      </div>`;

    const qgEl = document.getElementById("quickgo-panel");
    const qg = d.quickgo || {};
    if (qg.status !== "ok") {
      qgEl.innerHTML = `<div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 text-xs text-slate-400">No QuickGO Gene Ontology annotations were returned for this entry.</div>`;
      return;
    }

    const allGoItems = [
      ...(qg.biological_process || []),
      ...(qg.molecular_function || []),
      ...(qg.cellular_component || []),
    ];
    const presentCodes = Array.from(new Set(allGoItems.map((t) => String(t.evidence_code || "").toUpperCase()).filter(Boolean)));
    const legendCodes = presentCodes.length ? presentCodes : ["IDA", "IMP", "IPI", "IGI", "IEP", "EXP"];

    const legendItemsHtml = legendCodes
      .map((code) => {
        const info = GO_EVIDENCE_LEGEND[code] || {
          label: "Gene Ontology Evidence",
          tier: "Curated",
          detail: "Curated Gene Ontology evidence assertion.",
        };
        const isWetLab = info.tier === "Wet-Lab";
        return `
          <div class="flex items-start gap-2 text-[11px] bg-slate-900/70 border border-slate-800/80 rounded-lg px-2.5 py-2">
            <span class="shrink-0 font-mono font-bold px-1.5 py-0.5 rounded ${isWetLab ? "bg-emerald-950 text-emerald-300 border border-emerald-500/40" : "bg-slate-800 text-slate-300 border border-slate-700"}">${escapeHtml(code)}</span>
            <div class="min-w-0 leading-snug">
              <div class="font-semibold text-slate-200">${escapeHtml(info.label)}</div>
              <div class="text-slate-400">${escapeHtml(info.detail)}</div>
            </div>
          </div>`;
      })
      .join("");

    const col = (title, items, accent) => `
      <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 space-y-2.5">
        <h4 class="text-xs font-bold uppercase tracking-wider ${accent}">${title} (${items.length})</h4>
        ${items.length ? `<ul class="space-y-2">
          ${items.map((t) => {
            const code = String(t.evidence_code || "").toUpperCase();
            const meta = GO_EVIDENCE_LEGEND[code];
            const tip = meta ? `${code}: ${meta.label} (${meta.detail})` : code;
            return `
            <li class="text-xs bg-slate-900/90 border border-slate-800 rounded-lg p-2.5 space-y-1">
              <div class="flex items-start justify-between gap-2">
                <a href="${safeUrl(t.url)}" target="_blank" rel="noopener noreferrer" class="font-semibold text-slate-100 hover:text-sky-300">${escapeHtml(t.name)}</a>
                <span title="${escapeHtml(tip)}" class="shrink-0 cursor-help font-mono text-[10px] px-1.5 py-0.5 rounded ${t.is_experimental ? "bg-emerald-950 text-emerald-300 border border-emerald-500/40" : "bg-slate-800 text-slate-400"}">${escapeHtml(t.evidence_code)}</span>
              </div>
              <div class="font-mono text-[10px] text-slate-500">${escapeHtml(t.go_id)} · ${escapeHtml(t.qualifier || "")}</div>
            </li>`;
          }).join("")}
        </ul>` : `<p class="text-xs text-slate-500">None mapped.</p>`}
      </div>`;

    const rawScope = String(qg.evidence_scope || "Wet-Lab Experimental");
    const scopeLabel = rawScope === "Experimental" ? "Wet-Lab Verified" : rawScope === "Experimental + Curated" ? "Wet-Lab + Curated" : rawScope;

    qgEl.innerHTML = `
      <div class="space-y-4">
        <div class="flex flex-wrap items-center justify-between gap-2">
          <div class="flex flex-wrap items-center gap-2">
            <h3 class="text-base font-bold text-emerald-300">EMBL-EBI QuickGO Annotations</h3>
            <span class="text-[11px] font-semibold px-2.5 py-0.5 rounded-full bg-emerald-950/70 border border-emerald-500/40 text-emerald-300" title="In Gene Ontology, Experimental is the gold standard: function proven directly in laboratory assays rather than predicted computationally.">${escapeHtml(scopeLabel)}</span>
          </div>
          <a href="${safeUrl(qg.portal_url)}" target="_blank" rel="noopener noreferrer" class="text-xs text-emerald-400 hover:underline">Explore in QuickGO ↗</a>
        </div>

        <!-- Evidence Code Legend -->
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 space-y-3">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <span class="text-xs font-bold uppercase tracking-wider text-slate-300">Evidence Code Legend</span>
            <span class="text-[11px] text-slate-400">Green tags = wet-lab experimental proof (gold standard, not beta)</span>
          </div>
          <div class="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-3 gap-2">
            ${legendItemsHtml}
          </div>
        </div>

        <div class="grid grid-cols-1 md:grid-cols-3 gap-4">
          ${col("Biological Process", qg.biological_process || [], "text-sky-300")}
          ${col("Molecular Function", qg.molecular_function || [], "text-emerald-300")}
          ${col("Cellular Component", qg.cellular_component || [], "text-purple-300")}
        </div>
      </div>`;
  }

  // ---------------------------------------------------------------------------
  // Tab 5: Human Protein Atlas (Spatial Localization & Tissue Expression)
  // ---------------------------------------------------------------------------
  function renderHPAPanel(d) {
    const el = document.getElementById("hpa-panel");
    const hpa = d.hpa || {};
    if (hpa.status !== "ok") {
      el.innerHTML = `
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-6 text-sm text-slate-400">
          Human Protein Atlas (HPA) spatial localization and normal-tissue IHC expression are available strictly for <strong>Homo sapiens</strong> genes.
        </div>`;
      return;
    }

    const levelWidth = { high: "100%", medium: "66%", low: "33%", "not detected": "8%" };
    const levelColor = { high: "bg-emerald-500", medium: "bg-sky-500", low: "bg-amber-500", "not detected": "bg-slate-700" };
    const levelTextColor = { high: "text-emerald-300", medium: "text-sky-300", low: "text-amber-300", "not detected": "text-slate-500" };
    const normLevel = (v) => String(v || "").trim().toLowerCase();
    const displayLevel = (v) => {
      const n = normLevel(v);
      return n === "not detected" ? "Not detected" : (n ? n.charAt(0).toUpperCase() + n.slice(1) : "-");
    };
    const tissues = (hpa.ihc_tissues || []).slice(0, 18);
    const detectedCount = Number(hpa.ihc_detected_count) || tissues.filter((t) => ["high", "medium", "low"].includes(normLevel(t.level))).length;
    const rnaTissues = (hpa.top_rna_tissues || []).slice(0, 10);
    const maxNtpm = Math.max(1, ...rnaTissues.map((r) => Number(r.ntpm) || 0));

    el.innerHTML = `
      <div class="space-y-5">
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 flex flex-wrap items-start justify-between gap-4">
          <div class="space-y-2">
            <h3 class="text-base font-bold text-emerald-300">Human Protein Atlas: ${escapeHtml(hpa.gene_symbol)}</h3>
            <p class="text-xs text-slate-300">${escapeHtml(hpa.description || "")}</p>
            <div class="flex flex-wrap gap-1.5 pt-1">
              ${(hpa.protein_classes || []).map((pc) => `<span class="text-[11px] px-2 py-0.5 rounded-full bg-slate-800 text-slate-300 border border-slate-700">${escapeHtml(pc)}</span>`).join("")}
            </div>
          </div>
          <a href="${safeUrl(hpa.portal_url)}" target="_blank" rel="noopener noreferrer" class="px-3.5 py-2 rounded-lg bg-emerald-700 hover:bg-emerald-600 text-white text-xs font-semibold shrink-0">Open in HPA ↗</a>
        </div>

        <div class="grid grid-cols-1 md:grid-cols-2 gap-4">
          <!-- Subcellular Spatial Localization -->
          <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-3">
            <h4 class="text-xs font-bold uppercase tracking-wider text-sky-300">Subcellular Spatial Localization</h4>
            <div>
              <p class="text-[11px] text-slate-500 mb-1.5">Main Organelles</p>
              <div class="flex flex-wrap gap-2">
                ${(hpa.subcellular_main || []).length
                  ? hpa.subcellular_main.map((loc) => `<span class="px-3 py-1 rounded-lg bg-sky-950/70 border border-sky-500/40 text-sky-200 text-xs font-semibold">📍 ${escapeHtml(loc)}</span>`).join("")
                  : `<span class="text-xs text-slate-500">Not mapped</span>`}
              </div>
            </div>
            ${(hpa.subcellular_additional || []).length ? `
              <div>
                <p class="text-[11px] text-slate-500 mb-1.5">Additional Locations</p>
                <div class="flex flex-wrap gap-1.5">
                  ${hpa.subcellular_additional.map((loc) => `<span class="px-2.5 py-0.5 rounded-md bg-slate-900 border border-slate-700 text-slate-300 text-xs">${escapeHtml(loc)}</span>`).join("")}
                </div>
              </div>` : ""}
            <div class="border-t border-slate-800 pt-3 text-xs space-y-1 text-slate-300">
              <div><span class="text-slate-500">RNA Specificity:</span> ${escapeHtml(hpa.rna_tissue_specificity || "-")}</div>
              <div><span class="text-slate-500">RNA Distribution:</span> ${escapeHtml(hpa.rna_tissue_distribution || "-")}</div>
              ${hpa.rna_protein_agreement?.reliability ? `<div><span class="text-slate-500">RNA–Protein Reliability:</span> <span class="text-emerald-300 font-semibold">${escapeHtml(hpa.rna_protein_agreement.reliability)}</span></div>` : ""}
            </div>
          </div>

          <!-- Top Consensus RNA Expression -->
          <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-3">
            <h4 class="text-xs font-bold uppercase tracking-wider text-purple-300">Top RNA Expression (Consensus nTPM)</h4>
            ${rnaTissues.length ? `<div class="space-y-2">
              ${rnaTissues.map((rt) => {
                const ntpm = Number(rt.ntpm) || 0;
                const widthPct = Math.max(4, Math.min(100, Math.round((ntpm / maxNtpm) * 100)));
                return `
                <div class="text-xs space-y-0.5" title="${escapeHtml(rt.organ ? `${rt.tissue} (${rt.organ})` : rt.tissue)}">
                  <div class="flex justify-between gap-2 text-slate-300">
                    <span class="truncate">${escapeHtml(rt.tissue)}${rt.organ ? ` <span class="text-slate-500 text-[11px]">(${escapeHtml(rt.organ)})</span>` : ""}</span>
                    <span class="font-mono text-purple-300 shrink-0">${ntpm} nTPM</span>
                  </div>
                  <div class="w-full h-2 bg-slate-900 rounded-full overflow-hidden"><div class="h-full bg-gradient-to-r from-purple-500 to-sky-400 rounded-full" style="width:${widthPct}%"></div></div>
                </div>`;
              }).join("")}
            </div>` : `<p class="text-xs text-slate-500">Detailed nTPM tissue breakdown not returned for this entry.</p>`}
          </div>
        </div>

        <!-- IHC Protein Tissue Expression Matrix -->
        ${tissues.length ? `
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-3">
          <div class="flex items-center justify-between">
            <h4 class="text-xs font-bold uppercase tracking-wider text-emerald-300">Normal Tissue Protein Expression (IHC Staining)</h4>
            <span class="text-xs text-slate-400">${detectedCount} / ${hpa.ihc_total_tissues} tissues detected</span>
          </div>
          <div class="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-3 gap-2.5">
            ${tissues.map((t) => {
              const lk = normLevel(t.level);
              return `
              <div class="bg-slate-900/90 border border-slate-800 rounded-lg p-2.5 space-y-1.5">
                <div class="flex justify-between text-xs">
                  <span class="text-slate-200 capitalize truncate">${escapeHtml(t.tissue)}</span>
                  <span class="font-semibold text-[11px] ${levelTextColor[lk] || "text-slate-500"}">${escapeHtml(displayLevel(t.level))}</span>
                </div>
                <div class="w-full h-1.5 bg-slate-950 rounded-full overflow-hidden">
                  <div class="h-full ${levelColor[lk] || "bg-slate-700"} rounded-full" style="width:${levelWidth[lk] || "10%"}"></div>
                </div>
              </div>`;
            }).join("")}
          </div>
        </div>` : ""}
      </div>`;
  }

  // ---------------------------------------------------------------------------
  // Tab 6: STRING PPI Radial Network, ProtParam Biophysics & DNA Restriction Map
  // ---------------------------------------------------------------------------
  function renderStringAndBiophysicsPanel(d) {
    // 1. STRING PPI Network
    const strEl = document.getElementById("string-panel");
    const ppi = d.string_ppi || {};
    if (ppi.status === "ok" && (ppi.partners || []).length) {
      const partners = ppi.partners.slice(0, 8);
      const cx = 210;
      const cy = 145;
      const r = 104;
      const edges = [];
      const nodes = [];

      partners.forEach((p, idx) => {
        const angle = (2 * Math.PI * idx) / partners.length - Math.PI / 2;
        const x = cx + r * Math.cos(angle);
        const y = cy + r * Math.sin(angle);
        const score = Number(p.score) || 0;
        const rawLabel = String(p.partner || "");
        const label = rawLabel.slice(0, 10);
        const fontSize = label.length >= 8 ? 8 : label.length >= 6 ? 8.5 : 9.5;
        edges.push(`<line x1="${cx}" y1="${cy}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="#38bdf8" stroke-opacity="${Math.max(0.25, Math.min(1, score))}" stroke-width="${(score * 3).toFixed(1)}" />`);
        nodes.push(`
          <g>
            <title>${escapeHtml(rawLabel)} (score ${score})</title>
            <circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="26" fill="#0f172a" stroke="#10b981" stroke-width="2" />
            <text x="${x.toFixed(1)}" y="${(y + 3).toFixed(1)}" text-anchor="middle" fill="#e2e8f0" font-size="${fontSize}" font-weight="600">${escapeHtml(label)}</text>
          </g>`);
      });

      const centerLabel = String(ppi.query_gene || "Query").slice(0, 10);
      const centerFontSize = centerLabel.length >= 8 ? 9 : 10.5;
      const svg = `
        <svg viewBox="0 0 420 290" class="w-full max-w-md mx-auto">
          ${edges.join("")}
          ${nodes.join("")}
          <circle cx="${cx}" cy="${cy}" r="30" fill="#0284c7" stroke="#e0f2fe" stroke-width="2.5" />
          <text x="${cx}" y="${cy + 4}" text-anchor="middle" fill="#ffffff" font-size="${centerFontSize}" font-weight="700">${escapeHtml(centerLabel)}</text>
        </svg>`;

      strEl.innerHTML = `
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-4">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <h3 class="text-base font-bold text-sky-300">STRING Protein-Protein Interaction Network (TaxID ${escapeHtml(ppi.taxon_id)})</h3>
            <a href="${safeUrl(ppi.portal_url)}" target="_blank" rel="noopener noreferrer" class="text-xs text-sky-400 hover:underline">Explore full network in STRING ↗</a>
          </div>
          <div class="grid grid-cols-1 lg:grid-cols-2 gap-4 items-center">
            <div>${svg}</div>
            <div class="overflow-x-auto">
              <table class="w-full text-xs text-left">
                <thead class="text-slate-400 border-b border-slate-800">
                  <tr><th class="py-1.5">Partner</th><th class="py-1.5">Combined</th><th class="py-1.5">Exp</th><th class="py-1.5">DB</th><th class="py-1.5">Text</th></tr>
                </thead>
                <tbody class="divide-y divide-slate-800/60 font-mono">
                  ${partners.map((p) => `
                    <tr>
                      <td class="py-1.5 font-sans font-semibold text-emerald-300">${escapeHtml(p.partner)}</td>
                      <td class="py-1.5 text-white">${Number(p.score) || 0}</td>
                      <td class="py-1.5 text-slate-400">${Number(p.experimental) || 0}</td>
                      <td class="py-1.5 text-slate-400">${Number(p.database) || 0}</td>
                      <td class="py-1.5 text-slate-400">${Number(p.textmining) || 0}</td>
                    </tr>`).join("")}
                </tbody>
              </table>
            </div>
          </div>
        </div>`;
    } else {
      strEl.innerHTML = `<div class="bg-slate-950/70 border border-slate-800 rounded-xl p-4 text-xs text-slate-400">No high-confidence STRING interaction partners found (requires resolved gene symbol and NCBI Taxon ID).</div>`;
    }

    // 2. Whole-Protein ProtParam Dashboard
    const ppEl = document.getElementById("protparam-panel");
    const pp = d.protein_profile || {};
    if (pp.length_aa) {
      const ss = pp.secondary_structure_pct || {};
      ppEl.innerHTML = `
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-4">
          <h3 class="text-base font-bold text-emerald-300">Whole-Protein Physicochemical Profile (ProtParam)</h3>
          <div class="grid grid-cols-2 sm:grid-cols-4 gap-3 text-xs">
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">Length</div><div class="font-mono font-bold text-white text-sm mt-0.5">${pp.length_aa} aa</div></div>
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">Molecular Weight</div><div class="font-mono font-bold text-white text-sm mt-0.5">${pp.molecular_weight_kda} kDa</div></div>
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">Isoelectric Point (pI)</div><div class="font-mono font-bold text-sky-300 text-sm mt-0.5">${pp.isoelectric_point}</div></div>
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">Net Charge (pH 7.4)</div><div class="font-mono font-bold text-amber-300 text-sm mt-0.5">${pp.net_charge_ph74 > 0 ? "+" : ""}${pp.net_charge_ph74}</div></div>
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">GRAVY Hydropathy</div><div class="font-mono font-bold text-white text-sm mt-0.5">${pp.gravy}</div></div>
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">Instability Index</div><div class="font-mono font-bold ${pp.instability_index < 40 ? "text-emerald-300" : "text-amber-300"} text-sm mt-0.5">${pp.instability_index} (${escapeHtml(pp.stability_verdict)})</div></div>
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">Aromaticity</div><div class="font-mono font-bold text-white text-sm mt-0.5">${pp.aromaticity}</div></div>
            <div class="bg-slate-900 rounded-lg p-3"><div class="text-slate-500">Extinction (280 nm)</div><div class="font-mono font-bold text-white text-sm mt-0.5">${pp.extinction_coeff_reduced?.toLocaleString()} M⁻¹cm⁻¹</div></div>
          </div>
          <div class="text-xs text-slate-400">
            Predicted 2° Structure Propensities: <strong class="text-sky-300">α-Helix ${ss.helix}%</strong> · <strong class="text-emerald-300">Turn ${ss.turn}%</strong> · <strong class="text-purple-300">β-Sheet ${ss.sheet}%</strong>
          </div>
        </div>`;
    } else {
      ppEl.innerHTML = "";
    }

    // 3. DNA Metrics, ORF & Restriction Sites
    const dnaEl = document.getElementById("dna-orf-panel");
    const dna = d.dna_stats || {};
    const orf = d.orf || {};
    if (dna.length_bp) {
      const sites = dna.restriction_sites || [];
      dnaEl.innerHTML = `
        <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-3">
          <h3 class="text-base font-bold text-amber-300">Nucleotide Metrics, 6-Frame ORF &amp; Restriction Map</h3>
          <div class="flex flex-wrap gap-4 text-xs font-mono text-slate-300">
            <span>Length: <strong class="text-white">${dna.length_bp} bp</strong></span>
            <span>GC: <strong class="text-emerald-300">${dna.gc_pct}%</strong></span>
            <span>CpG O/E: <strong class="text-sky-300">${dna.cpg_oe_ratio}</strong></span>
            ${orf.protein_length_aa ? `<span>Best ORF: <strong class="text-amber-300">Frame ${orf.frame > 0 ? "+" : ""}${orf.frame} (${orf.start_nt}..${orf.end_nt} nt, ${orf.coverage_pct}% cov)</strong> · ${escapeHtml(orf.genetic_code_name)}</span>` : ""}
          </div>
          ${(orf.warnings || []).length ? `<div class="p-3 rounded-lg bg-amber-950/40 border border-amber-500/30 text-xs text-amber-200">${orf.warnings.map((w) => `<p>⚠️ ${escapeHtml(w)}</p>`).join("")}</div>` : ""}
          <div>
            <p class="text-xs text-slate-400 mb-2">Common Cloning Restriction Sites Found (${sites.length}):</p>
            <div class="flex flex-wrap gap-2">
              ${sites.length
                ? sites.map((s) => `<span class="text-xs font-mono px-2.5 py-1 rounded-md bg-slate-900 border border-slate-700 text-slate-200"><strong class="text-amber-300">${escapeHtml(s.enzyme)}</strong> (${escapeHtml(s.motif)}) ×${s.count} @ ${s.positions.slice(0, 4).join(",")}</span>`).join("")
                : `<span class="text-xs text-slate-500">0 cut sites among the 14 standard cloning enzymes (clean for cloning!).</span>`}
            </div>
          </div>
        </div>`;
    } else {
      dnaEl.innerHTML = "";
    }
  }

  // ---------------------------------------------------------------------------
  // Tab 7: Exports & Programmatic Developer API Snippets
  // ---------------------------------------------------------------------------
  function renderExportPanel(data) {
    const el = document.getElementById("export-panel");
    const base = window.location.origin;
    const pid = encodeURIComponent(data.id);

    const exports = [
      { fmt: "json", label: "Full Multi-Omics JSON", desc: "Machine-readable dossier + provenance for Python/R pipelines" },
      { fmt: "md", label: "Markdown Report (.md)", desc: "Both Plain-English & Technical Bioinformatician briefs" },
      { fmt: "pdb", label: "3D Coordinates (.pdb)", desc: `${escapeHtml(data.structure_source || "AlphaFold DB / RCSB / ESMFold")} atomic structure file`, disabled: !data.pdb_data },
      { fmt: "fasta", label: "Protein / Query FASTA", desc: "Translated amino acid or normalized input FASTA" },
      { fmt: "csv", label: "Variants Summary (.csv)", desc: "Biophysics, 3D burial, and VEP/AlphaMissense table" },
    ];

    const curlSnippet = `curl -X GET "${base}/api/status/${pid}/" \\\n  -H "Authorization: Token <YOUR_TOKEN>"`;
    const pySnippet =
      `import requests\n\n` +
      `headers = {"Authorization": "Token <YOUR_TOKEN>"}\n` +
      `resp = requests.post(\n` +
      `    "${base}/api/analyze/",\n` +
      `    headers=headers,\n` +
      `    json={"raw_text": "TP53 p.R248Q", "input_mode": "variant"},\n` +
      `)\n` +
      `project_id = resp.json()["id"]\n` +
      `dossier = requests.get(\n` +
      `    f"${base}/api/status/{project_id}/",\n` +
      `    headers=headers,\n` +
      `).json()`;

    el.innerHTML = `
      <div class="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-3 gap-3">
        ${exports.map((ex) =>
          ex.disabled
            ? `<div class="bg-slate-950/40 border border-slate-800/60 rounded-xl p-4 opacity-50"><div class="font-semibold text-sm text-slate-400">${ex.label}</div><p class="text-xs text-slate-500 mt-1">Unavailable for this project</p></div>`
            : `<a href="/api/projects/${pid}/export/${encodeURIComponent(ex.fmt)}/" class="block bg-slate-950/80 hover:bg-slate-800/80 border border-slate-800 hover:border-sky-500/50 rounded-xl p-4 transition">
                <div class="font-semibold text-sm text-sky-300">⬇ ${ex.label}</div>
                <p class="text-xs text-slate-400 mt-1">${ex.desc}</p>
               </a>`
        ).join("")}
      </div>

      <div class="bg-slate-950/70 border border-slate-800 rounded-xl p-5 space-y-4">
        <div class="flex items-center justify-between">
          <h3 class="text-sm font-bold text-slate-200">Scriptable REST API (Jupyter / Snakemake / Nextflow)</h3>
          <a href="/api/docs/" class="text-xs text-sky-400 hover:underline">Open Swagger / OpenAPI Docs ↗</a>
        </div>
        <div class="grid grid-cols-1 lg:grid-cols-2 gap-4">
          <div>
            <p class="text-xs text-slate-400 mb-1.5">cURL</p>
            <pre class="bg-slate-900 border border-slate-800 rounded-lg p-3 text-xs font-mono text-emerald-300 overflow-x-auto">${escapeHtml(curlSnippet)}</pre>
          </div>
          <div>
            <p class="text-xs text-slate-400 mb-1.5">Python</p>
            <pre class="bg-slate-900 border border-slate-800 rounded-lg p-3 text-xs font-mono text-sky-300 overflow-x-auto">${escapeHtml(pySnippet)}</pre>
          </div>
        </div>
      </div>`;
  }

  // ---------------------------------------------------------------------------
  // Auto-Load Permalink Project if /projects/<uuid>/ was requested directly
  // ---------------------------------------------------------------------------
  const preloadId = root?.dataset?.preloadId;
  if (preloadId) {
    loadProject(preloadId);
  }
})();
