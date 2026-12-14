import { readFileSync, mkdirSync, writeFileSync } from "node:fs";
import { dirname, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import satori from "satori";
import { Resvg } from "@resvg/resvg-js";

const __dirname = dirname(fileURLToPath(import.meta.url));
const repoRoot = resolve(__dirname, "..", "..");
const outDir = resolve(repoRoot, "static", "img", "og");
mkdirSync(outDir, { recursive: true });

const loadFont = (relPath) => readFileSync(resolve(__dirname, "node_modules", relPath));

const fonts = [
  {
    name: "Inter",
    data: loadFont("@fontsource/inter/files/inter-latin-400-normal.woff"),
    weight: 400,
    style: "normal",
  },
  {
    name: "Inter",
    data: loadFont("@fontsource/inter/files/inter-latin-500-normal.woff"),
    weight: 500,
    style: "normal",
  },
  {
    name: "Inter",
    data: loadFont("@fontsource/inter/files/inter-latin-600-normal.woff"),
    weight: 600,
    style: "normal",
  },
  {
    name: "Inter",
    data: loadFont("@fontsource/inter/files/inter-latin-700-normal.woff"),
    weight: 700,
    style: "normal",
  },
  {
    name: "JetBrains Mono",
    data: loadFont("@fontsource/jetbrains-mono/files/jetbrains-mono-latin-400-normal.woff"),
    weight: 400,
    style: "normal",
  },
  {
    name: "JetBrains Mono",
    data: loadFont("@fontsource/jetbrains-mono/files/jetbrains-mono-latin-500-normal.woff"),
    weight: 500,
    style: "normal",
  },
];

const logoPngBase64 = readFileSync(resolve(repoRoot, "static", "img", "favicon-192x192.png")).toString("base64");
const logoDataUri = `data:image/png;base64,${logoPngBase64}`;

const cards = [
  {
    file: "home.png",
    routePath: "",
    eyebrow: "BIOINFORMATICS WORKBENCH",
    headlineLine1: "From Raw Sequence",
    headlineLine2: "to Biological Story.",
    accentColor: "#38bdf8",
    subtitle:
      "Translate DNA, RNA, proteins, VCFs, HGVS variants, and gene IDs into 3D structures, domain tracks, ontologies, and multi-omics briefs.",
    tags: ["UniProt", "QuickGO", "HPA", "AlphaFold", "AlphaGenome"],
  },
  {
    file: "docs.png",
    routePath: "/docs",
    eyebrow: "DOCUMENTATION & FIELD GUIDE",
    headlineLine1: "How to Use",
    headlineLine2: "GeneRosetta.",
    accentColor: "#38bdf8",
    subtitle:
      "A clear guide to supported biological inputs, pipeline stages, 3D pLDDT confidence, domain maps, clinical variant scores, and API limits.",
    tags: ["8 Guided Sections", "Input Formats", "Glossary", "REST API"],
  },
  {
    file: "api-docs.png",
    routePath: "/api/docs",
    eyebrow: "OPENAPI 3.0 / SWAGGER REFERENCE",
    headlineLine1: "Interactive",
    headlineLine2: "REST API.",
    accentColor: "#34d399",
    subtitle:
      "Submit biological inputs programmatically, poll asynchronous Celery jobs, inspect OpenAPI schemas, and export JSON, CSV, or PDB files.",
    tags: ["Token & Session Auth", "JSON, CSV & PDB", "OpenAPI 3.0"],
  },
  {
    file: "login.png",
    routePath: "/accounts/login",
    eyebrow: "RESEARCHER ACCESS",
    headlineLine1: "Sign In to",
    headlineLine2: "GeneRosetta.",
    accentColor: "#38bdf8",
    subtitle:
      "Access your saved sequence analyses, 3D structure dossiers, shareable permalinks, and personal REST API tokens via email or Google.",
    tags: ["Google OAuth2", "Email & Password", "Guest Session Claim"],
  },
  {
    file: "signup.png",
    routePath: "/accounts/signup",
    eyebrow: "CREATE ACCOUNT",
    headlineLine1: "Start Your",
    headlineLine2: "Research Workspace.",
    accentColor: "#34d399",
    subtitle:
      "Keep permanent analysis history, migrate guest session runs automatically, share public reports, and unlock higher API rate limits.",
    tags: ["Free & Open Source", "Saved History", "90 req/hr API"],
  },
  {
    file: "projects.png",
    routePath: "/projects",
    eyebrow: "ANALYSIS WORKSPACE & DOSSIERS",
    headlineLine1: "Saved Analyses &",
    headlineLine2: "Shared Reports.",
    accentColor: "#38bdf8",
    subtitle:
      "Explore multi-database biological reports uniting AlphaFold structures, InterPro domains, QuickGO terms, HPA expression, and VEP variants.",
    tags: ["3D Structure Viewer", "Variant Impact", "Exportable Briefs"],
  },
];

function buildCardElement(card) {
  const tagNodes = [];
  card.tags.forEach((tag, idx) => {
    if (idx > 0) {
      tagNodes.push({
        type: "span",
        props: {
          style: {
            color: "#334155",
            fontFamily: "JetBrains Mono",
            fontSize: 15,
            fontWeight: 400,
          },
          children: "/",
        },
      });
    }
    tagNodes.push({
      type: "span",
      props: {
        style: {
          color: "#cbd5e1",
          fontFamily: "JetBrains Mono",
          fontSize: 15,
          fontWeight: 400,
        },
        children: tag,
      },
    });
  });

  return {
    type: "div",
    props: {
      style: {
        width: "1200px",
        height: "630px",
        display: "flex",
        flexDirection: "column",
        backgroundColor: "#040712",
        backgroundImage:
          "radial-gradient(circle at 86% 14%, rgba(56, 189, 248, 0.14) 0%, rgba(16, 185, 129, 0.05) 36%, rgba(4, 7, 18, 0) 68%)",
        color: "#f8fafc",
        fontFamily: "Inter",
        position: "relative",
      },
      children: [
        // Top precision accent bar
        {
          type: "div",
          props: {
            style: {
              width: "1200px",
              height: "5px",
              backgroundImage: "linear-gradient(90deg, #38bdf8 0%, #22d3ee 52%, #10b981 100%)",
              display: "flex",
            },
          },
        },
        // Main padded editorial canvas
        {
          type: "div",
          props: {
            style: {
              flex: 1,
              display: "flex",
              flexDirection: "column",
              justifyContent: "space-between",
              padding: "56px 76px 52px 76px",
            },
            children: [
              // Top brand & route bar
              {
                type: "div",
                props: {
                  style: {
                    display: "flex",
                    flexDirection: "row",
                    justifyContent: "space-between",
                    alignItems: "center",
                    width: "100%",
                  },
                  children: [
                    {
                      type: "div",
                      props: {
                        style: {
                          display: "flex",
                          flexDirection: "row",
                          alignItems: "center",
                          gap: "14px",
                        },
                        children: [
                          {
                            type: "img",
                            props: {
                              src: logoDataUri,
                              width: 42,
                              height: 42,
                              style: {
                                width: "42px",
                                height: "42px",
                              },
                            },
                          },
                          {
                            type: "span",
                            props: {
                              style: {
                                fontFamily: "Inter",
                                fontSize: 28,
                                fontWeight: 700,
                                letterSpacing: "-0.03em",
                                color: "#f8fafc",
                              },
                              children: "GeneRosetta",
                            },
                          },
                        ],
                      },
                    },
                    {
                      type: "div",
                      props: {
                        style: {
                          display: "flex",
                          flexDirection: "row",
                          alignItems: "center",
                          padding: "10px 20px",
                          borderRadius: "9999px",
                          border: "1px solid #1e293b",
                          backgroundColor: "#0b1222",
                          fontFamily: "JetBrains Mono",
                          fontSize: 15,
                          fontWeight: 500,
                        },
                        children: [
                          {
                            type: "span",
                            props: {
                              style: { color: "#94a3b8" },
                              children: "generosetta.binarybase.systems",
                            },
                          },
                          ...(card.routePath
                            ? [
                                {
                                  type: "span",
                                  props: {
                                    style: { color: card.accentColor },
                                    children: card.routePath,
                                  },
                                },
                              ]
                            : []),
                        ],
                      },
                    },
                  ],
                },
              },

              // Center editorial typography block
              {
                type: "div",
                props: {
                  style: {
                    display: "flex",
                    flexDirection: "column",
                    gap: "22px",
                    marginTop: "10px",
                    marginBottom: "10px",
                  },
                  children: [
                    {
                      type: "div",
                      props: {
                        style: {
                          display: "flex",
                          flexDirection: "row",
                          alignItems: "center",
                          gap: "10px",
                        },
                        children: [
                          {
                            type: "div",
                            props: {
                              style: {
                                width: "8px",
                                height: "8px",
                                borderRadius: "9999px",
                                backgroundColor: card.accentColor,
                                display: "flex",
                              },
                            },
                          },
                          {
                            type: "span",
                            props: {
                              style: {
                                fontFamily: "JetBrains Mono",
                                fontSize: 15,
                                fontWeight: 500,
                                letterSpacing: "0.14em",
                                color: card.accentColor,
                              },
                              children: card.eyebrow,
                            },
                          },
                        ],
                      },
                    },
                    {
                      type: "div",
                      props: {
                        style: {
                          display: "flex",
                          flexDirection: "column",
                          fontFamily: "Inter",
                          fontSize: 68,
                          fontWeight: 700,
                          lineHeight: 1.06,
                          letterSpacing: "-0.035em",
                        },
                        children: [
                          {
                            type: "span",
                            props: {
                              style: { color: "#f8fafc" },
                              children: card.headlineLine1,
                            },
                          },
                          {
                            type: "span",
                            props: {
                              style: { color: card.accentColor },
                              children: card.headlineLine2,
                            },
                          },
                        ],
                      },
                    },
                    {
                      type: "div",
                      props: {
                        style: {
                          fontFamily: "Inter",
                          fontSize: 24,
                          fontWeight: 400,
                          lineHeight: 1.48,
                          color: "#94a3b8",
                          maxWidth: "960px",
                        },
                        children: card.subtitle,
                      },
                    },
                  ],
                },
              },

              // Bottom hairline metadata bar
              {
                type: "div",
                props: {
                  style: {
                    display: "flex",
                    flexDirection: "row",
                    justifyContent: "space-between",
                    alignItems: "center",
                    borderTop: "1px solid #1e293b",
                    paddingTop: "24px",
                    width: "100%",
                  },
                  children: [
                    {
                      type: "div",
                      props: {
                        style: {
                          display: "flex",
                          flexDirection: "row",
                          alignItems: "center",
                          gap: "12px",
                        },
                        children: tagNodes,
                      },
                    },
                    {
                      type: "div",
                      props: {
                        style: {
                          display: "flex",
                          flexDirection: "row",
                          alignItems: "center",
                          gap: "6px",
                          fontFamily: "Inter",
                          fontSize: 16,
                        },
                        children: [
                          {
                            type: "span",
                            props: {
                              style: { color: "#64748b", fontWeight: 400 },
                              children: "Open-sourced by",
                            },
                          },
                          {
                            type: "span",
                            props: {
                              style: { color: "#f8fafc", fontWeight: 600 },
                              children: "BinaryBase Systems",
                            },
                          },
                        ],
                      },
                    },
                  ],
                },
              },
            ],
          },
        },
      ],
    },
  };
}

for (const card of cards) {
  const svg = await satori(buildCardElement(card), {
    width: 1200,
    height: 630,
    fonts,
  });

  const resvg = new Resvg(svg, {
    fitTo: { mode: "width", value: 1200 },
  });
  const pngBuffer = resvg.render().asPng();
  const outPath = resolve(outDir, card.file);
  writeFileSync(outPath, pngBuffer);
  console.log(`Generated ${card.file} (${pngBuffer.length} bytes, 1200x630)`);
}
