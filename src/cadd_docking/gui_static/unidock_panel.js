import {
  backendSection,
  checkbox,
  collapsible,
  createPathOrFileInput,
  field,
  formatJobOptionLabel,
  input,
  modeSwitchSection,
  numberInput,
  row,
  select,
  stepSection,
  submitBar,
  textarea,
  toolHero,
} from "../../assets/plugin_uikit.js";
import { createDockingMolstarViewer } from "../../assets/molstar_viewer.js";
import { basePath, fetchJson } from "./common.js";

const buildRunPanel = () => {
  const root = document.createElement("div");
  root.style.display = "grid";
  root.style.gap = "1rem";

  const hero = toolHero("UniDock", "Configure and submit GPU docking jobs with a guided workflow.");

  const receptorPicker = createPathOrFileInput(".pdb,.pdbqt", {
    pathPlaceholder: "/shared/path/protein.pdbqt",
  });
  const flexPicker = createPathOrFileInput(".pdb,.pdbqt", {
    pathPlaceholder: "/shared/path/flex.pdbqt",
  });
  const referencePicker = createPathOrFileInput(".sdf,.pdb,.pdbqt", {
    pathPlaceholder: "/shared/path/reference.sdf",
  });
  const singleLigandPicker = createPathOrFileInput(".sdf,.pdbqt", {
    pathPlaceholder: "/shared/path/ligand.sdf",
  });
  const ligandIndexPicker = createPathOrFileInput(".index,.txt", {
    pathPlaceholder: "/shared/path/ligands.index",
  });
  const multiSdfPicker = createPathOrFileInput(".sdf", {
    pathPlaceholder: "/shared/path/ligands.sdf",
  });

  const batchSize = numberInput(1000);
  const runLigandPrep = checkbox(false);
  const ligandPrepBatchSize = numberInput(10000);
  const ligandPrepTimeoutSeconds = numberInput(3600);
  const centerX = numberInput("");
  const centerY = numberInput("");
  const centerZ = numberInput("");
  const sizeX = numberInput(20);
  const sizeY = numberInput(20);
  const sizeZ = numberInput(20);

  const scoring = select(["vina", "ad4", "vinardo"]);
  const searchMode = select([
    { value: "balance", label: "balance" },
    { value: "fast", label: "fast" },
    { value: "detail", label: "detail" },
    { value: "", label: "None (use manual exhaustiveness/max_step)" },
  ]);

  const exhaustiveness = numberInput(384);
  const numModes = numberInput(9);
  const seed = numberInput(0);
  const maxGpuMemory = numberInput(0);
  const keepTemporaryFiles = checkbox(false);
  const maxPendingPostprocessBatches = numberInput(2);
  const outputDirName = input("text", "docked_out");
  outputDirName.value = "docked_out";
  const extraArgs = textarea("extra unidock args, one per line");

  const sourceMode = select([
    { value: "single", label: "Single ligand file" },
    { value: "index", label: "Ligand index file" },
    { value: "multi", label: "Multi-structure SDF" },
  ]);

  const singleSourceRow = row([field("Single ligand", singleLigandPicker.wrap)]);
  const indexSourceRow = row([field("Ligand index file", ligandIndexPicker.wrap)]);
  const multiSourceRow = row([
    field("Multi-structure SDF", multiSdfPicker.wrap),
    field("Batch size (for multi-SDF)", batchSize),
  ]);
  const setSourceMode = () => {
    const mode = sourceMode.value;
    singleSourceRow.style.display = mode === "single" ? "grid" : "none";
    indexSourceRow.style.display = mode === "index" ? "grid" : "none";
    multiSourceRow.style.display = mode === "multi" ? "grid" : "none";
  };
  sourceMode.onchange = setSourceMode;

  const inputStep = stepSection(1, "Inputs", "Complete receptor, ligands, and binding-site setup.");

  const receptorBlock = collapsible("Receptor", true);
  receptorBlock.body.appendChild(
    row([
      field("Receptor (.pdb/.pdbqt)", receptorPicker.wrap, {
        required: true,
        tip: "Required. PDB is auto-prepared to PDBQT before docking.",
      }),
    ])
  );
  const receptorOptional = document.createElement("details");
  receptorOptional.style.borderTop = "1px solid #e2e8f0";
  receptorOptional.style.paddingTop = "0.5rem";
  const receptorOptionalSummary = document.createElement("summary");
  receptorOptionalSummary.textContent = "Optional receptor settings";
  receptorOptionalSummary.style.cursor = "pointer";
  receptorOptionalSummary.style.color = "var(--optional-ink, #334155)";
  const receptorOptionalBody = document.createElement("div");
  receptorOptionalBody.style.marginTop = "0.6rem";
  receptorOptionalBody.appendChild(
    field("Flexible receptor file", flexPicker.wrap, {
      tip: "Optional PDB/PDBQT file for flexible side chains.",
    })
  );
  receptorOptional.appendChild(receptorOptionalSummary);
  receptorOptional.appendChild(receptorOptionalBody);
  receptorBlock.body.appendChild(receptorOptional);

  const ligandsBlock = collapsible("Ligands", true);
  ligandsBlock.body.appendChild(
    row([
      field("Ligand source", sourceMode, {
        required: true,
        tip: "Choose exactly one mode.",
      }),
    ])
  );
  singleSourceRow.replaceChildren(
    field("Single ligand file", singleLigandPicker.wrap, {
      required: true,
      tip: "One .sdf or .pdbqt ligand.",
    })
  );
  indexSourceRow.replaceChildren(
    field("Ligand index file", ligandIndexPicker.wrap, {
      required: true,
      tip: "Text file with one ligand path per line.",
    })
  );
  multiSourceRow.replaceChildren(
    field("Multi-structure SDF", multiSdfPicker.wrap, {
      required: true,
      tip: "SDF with many molecules that will be batched.",
    }),
    field("Batch size", batchSize, {
      tip: "Number of molecules per UniDock batch.",
    })
  );
  ligandsBlock.body.appendChild(singleSourceRow);
  ligandsBlock.body.appendChild(indexSourceRow);
  ligandsBlock.body.appendChild(multiSourceRow);
  ligandsBlock.body.appendChild(
    row([
      field("Run ligand preparation", runLigandPrep, {
        tip: "Runs unidocktools ligandprep on SDF ligands before docking.",
      }),
      field("Ligandprep batch size", ligandPrepBatchSize, {
        tip: "Passed as -bs to unidocktools ligandprep.",
      }),
      field("Ligandprep timeout (s)", ligandPrepTimeoutSeconds, {
        tip: "Max runtime for one ligandprep call; timed-out prep is terminated and job fails fast.",
      }),
    ])
  );

  const bindingBlock = collapsible("Binding Site", true);
  const pocketModeSwitch = modeSwitchSection({
    label: "Binding-site mode",
    tip: "Auto uses reference ligand; Manual requires center and box size.",
    modes: [
      { value: "auto", label: "From reference ligand" },
      { value: "manual", label: "Manual box" },
    ],
    defaultMode: "auto",
  });

  const autoCenterX = input("text", "Inferred");
  const autoCenterY = input("text", "Inferred");
  const autoCenterZ = input("text", "Inferred");
  const autoSizeX = input("text", "Inferred");
  const autoSizeY = input("text", "Inferred");
  const autoSizeZ = input("text", "Inferred");
  [autoCenterX, autoCenterY, autoCenterZ, autoSizeX, autoSizeY, autoSizeZ].forEach((el) => {
    el.readOnly = true;
    el.style.background = "var(--readonly-bg, #f1f5f9)";
    el.style.color = "var(--readonly-ink, #64748b)";
    el.style.border = "1px solid var(--border, #e2e8f0)";
    el.value = "Inferred at runtime";
  });

  const autoModePanel = document.createElement("div");
  autoModePanel.style.display = "grid";
  autoModePanel.style.gap = "0.8rem";
  autoModePanel.appendChild(
    row([
      field("Reference ligand", referencePicker.wrap, {
        required: true,
        tip: "Reference .sdf/.pdb/.pdbqt used to infer docking-center geometry.",
      }),
    ])
  );
  autoModePanel.appendChild(
    row([
      field("Center X", autoCenterX),
      field("Center Y", autoCenterY),
      field("Center Z", autoCenterZ),
      field("Size X", autoSizeX),
      field("Size Y", autoSizeY),
      field("Size Z", autoSizeZ),
    ])
  );
  const editManual = document.createElement("button");
  editManual.type = "button";
  editManual.textContent = "Edit manually";
  editManual.style.padding = "0.4rem 0.7rem";
  editManual.style.border = "1px solid var(--ghost-border, #cbd5e1)";
  editManual.style.borderRadius = "0.5rem";
  editManual.style.background = "var(--ghost-bg, #ffffff)";
  editManual.style.color = "var(--ghost-ink, #0f172a)";
  editManual.style.width = "fit-content";
  editManual.style.cursor = "pointer";
  autoModePanel.appendChild(editManual);

  const manualModePanel = document.createElement("div");
  manualModePanel.style.display = "grid";
  manualModePanel.style.gap = "0.8rem";
  manualModePanel.appendChild(
    row([
      field("Center X", centerX, { required: true }),
      field("Center Y", centerY, { required: true }),
      field("Center Z", centerZ, { required: true }),
      field("Size X", sizeX, { required: true }),
      field("Size Y", sizeY, { required: true }),
      field("Size Z", sizeZ, { required: true }),
    ])
  );

  const refreshAutoPreview = () => {
    autoCenterX.value = centerX.value || "Inferred at runtime";
    autoCenterY.value = centerY.value || "Inferred at runtime";
    autoCenterZ.value = centerZ.value || "Inferred at runtime";
    autoSizeX.value = sizeX.value || "20";
    autoSizeY.value = sizeY.value || "20";
    autoSizeZ.value = sizeZ.value || "20";
  };

  const setPocketMode = () => {
    pocketModeSwitch.setMode(pocketModeSwitch.getMode());
  };
  editManual.onclick = () => {
    pocketModeSwitch.modeSelect.value = "manual";
    setPocketMode();
  };
  [centerX, centerY, centerZ, sizeX, sizeY, sizeZ].forEach((el) => {
    el.oninput = refreshAutoPreview;
  });

  pocketModeSwitch.addModePanel("auto", autoModePanel);
  pocketModeSwitch.addModePanel("manual", manualModePanel);
  bindingBlock.body.appendChild(pocketModeSwitch.root);

  inputStep.body.appendChild(receptorBlock.details);
  inputStep.body.appendChild(ligandsBlock.details);
  inputStep.body.appendChild(bindingBlock.details);

  const dockingStep = stepSection(2, "Docking Parameters", "Set UniDock scoring/search controls and output behavior.");
  dockingStep.body.appendChild(
    row([
      field("Scoring", scoring),
      field("Search mode", searchMode),
      field("Exhaustiveness", exhaustiveness),
      field("Num modes", numModes),
      field("Seed", seed),
      field("Max GPU memory (MB)", maxGpuMemory, {
        tip: "0 lets UniDock use all available GPU memory.",
      }),
      field("Output dir name", outputDirName),
      field("Keep temporary files", keepTemporaryFiles),
      field("Max pending postprocess batches", maxPendingPostprocessBatches, {
        tip: "How many completed batches can wait for post-processing while docking continues.",
      }),
    ])
  );
  dockingStep.body.appendChild(field("Extra unidock args", extraArgs));

  const runtimeStep = backendSection();
  const actions = submitBar("Submit UniDock Job");

  const loadBackends = async () => {
    actions.setStatus("Detecting backends...");
    try {
      const data = await fetchJson("/api/v1/ext/docking/unidock/backends");
      runtimeStep.setBackends(data.available || ["local"], data.default || "local");
      actions.setStatus("");
    } catch (err) {
      actions.setStatus(`Backend detection failed: ${err.message || err}`, "error");
    }
  };

  actions.button.onclick = async () => {
    try {
      actions.setBusy(true);
      if (!receptorPicker.hasSelection()) {
        throw new Error("Receptor file is required.");
      }

      const mode = sourceMode.value;
      const hasSingle = singleLigandPicker.hasSelection();
      const hasIndex = ligandIndexPicker.hasSelection();
      const hasMulti = multiSdfPicker.hasSelection();
      if ((mode === "single" && !hasSingle) || (mode === "index" && !hasIndex) || (mode === "multi" && !hasMulti)) {
        throw new Error("Please select the ligand file for the chosen ligand source mode.");
      }
      const autoPocket = pocketModeSwitch.getMode() === "auto";
      const hasReference = referencePicker.hasSelection();
      if (autoPocket && !hasReference) {
        throw new Error("Binding-site mode 'From reference ligand' requires a reference ligand file.");
      }
      if (!autoPocket && (centerX.value === "" || centerY.value === "" || centerZ.value === "")) {
        throw new Error("Manual box mode requires center X/Y/Z.");
      }

      const formData = new FormData();
      receptorPicker.appendToFormData(formData, "receptor_file", "receptor_path");
      flexPicker.appendToFormData(formData, "flex_file", "flex_path");
      referencePicker.appendToFormData(formData, "reference_ligand_file", "reference_ligand_path");
      if (mode === "single") {
        singleLigandPicker.appendToFormData(formData, "single_ligand_file", "single_ligand_path");
      }
      if (mode === "index") {
        ligandIndexPicker.appendToFormData(formData, "ligand_index_file", "ligand_index_path");
      }
      if (mode === "multi") {
        multiSdfPicker.appendToFormData(formData, "ligand_multisdf_file", "ligand_multisdf_path");
      }

      if (!autoPocket) {
        formData.append("center_x", centerX.value);
        formData.append("center_y", centerY.value);
        formData.append("center_z", centerZ.value);
      }
      formData.append("size_x", String(Number(sizeX.value || 20)));
      formData.append("size_y", String(Number(sizeY.value || 20)));
      formData.append("size_z", String(Number(sizeZ.value || 20)));
      formData.append("batch_size", mode === "multi" ? String(Number(batchSize.value || 0) || "") : "");
      formData.append("run_ligandprep", runLigandPrep.checked ? "true" : "false");
      formData.append("ligandprep_batch_size", String(Number(ligandPrepBatchSize.value || 10000)));
      formData.append("ligandprep_timeout_seconds", String(Number(ligandPrepTimeoutSeconds.value || 3600)));
      formData.append("scoring", scoring.value);
      formData.append("search_mode", searchMode.value);
      formData.append("exhaustiveness", String(Number(exhaustiveness.value || 384)));
      formData.append("num_modes", String(Number(numModes.value || 9)));
      formData.append("seed", String(Number(seed.value || 0)));
      formData.append("max_gpu_memory", String(Number(maxGpuMemory.value || 0)));
      formData.append("output_dir_name", outputDirName.value || "docked_out");
      formData.append("keep_temporary_files", keepTemporaryFiles.checked ? "true" : "false");
      formData.append(
        "max_pending_postprocess_batches",
        String(Number(maxPendingPostprocessBatches.value || 2))
      );
      formData.append("extra_unidock_args", extraArgs.value || "");
      formData.append("backend", runtimeStep.backendSelect.value);
      formData.append("job_name", runtimeStep.jobName.value || "");

      formData.append("slurm_partition", runtimeStep.slurm.partition.value || "");
      formData.append("slurm_time", runtimeStep.slurm.time.value || "");
      formData.append("slurm_account", runtimeStep.slurm.account.value || "");
      formData.append("slurm_nodes", String(Number(runtimeStep.slurm.nodes.value || 1)));
      formData.append("slurm_ntasks", String(Number(runtimeStep.slurm.ntasks.value || 1)));
      formData.append("slurm_cpus_per_task", String(Number(runtimeStep.slurm.cpusPerTask.value || 1)));
      formData.append("sbatch_options", runtimeStep.slurm.sbatchOptions.value || "");
      formData.append("slurm_setup_commands", runtimeStep.slurm.setupCommands.value || "");
      runtimeStep.slurm.envPackFile.appendToFormData(
        formData,
        "slurm_env_pack_file",
        "slurm_env_pack_path"
      );
      runtimeStep.slurm.wheelhouseFile.appendToFormData(
        formData,
        "slurm_wheelhouse_file",
        "slurm_wheelhouse_path"
      );
      runtimeStep.slurm.requirementsFile.appendToFormData(
        formData,
        "slurm_requirements_file",
        "slurm_requirements_path"
      );

      actions.setStatus("Submitting job...");

      const response = await fetch(`${basePath()}/api/v1/ext/docking/unidock/run-upload`, {
        method: "POST",
        body: formData,
        credentials: "same-origin",
      });
      const payload = await response.json().catch(() => ({}));
      if (!response.ok) {
        const detail = payload?.detail || `Request failed (${response.status})`;
        throw new Error(typeof detail === "string" ? detail : JSON.stringify(detail));
      }

      actions.setStatus(`Submitted job ${payload.job_id} on backend ${payload.backend}.`, "success");
    } catch (err) {
      actions.setStatus(`Submission failed: ${err.message || err}`, "error");
    } finally {
      actions.setBusy(false);
    }
  };

  root.appendChild(hero);
  root.appendChild(inputStep.panel);
  root.appendChild(dockingStep.panel);
  root.appendChild(runtimeStep.panel);
  root.appendChild(actions.container);

  setSourceMode();
  setPocketMode();
  refreshAutoPreview();
  loadBackends();
  return root;
};

const buildAnalysisPanel = () => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";

  const controls = document.createElement("div");
  controls.style.display = "flex";
  controls.style.gap = "0.6rem";
  controls.style.flexWrap = "wrap";

  const jobSelect = document.createElement("select");
  jobSelect.style.padding = "0.5rem 0.7rem";
  jobSelect.style.border = "1px solid #e2e8f0";
  jobSelect.style.borderRadius = "0.6rem";
  jobSelect.style.minWidth = "320px";

  const refresh = document.createElement("button");
  refresh.textContent = "Refresh Jobs";
  refresh.style.border = "1px solid var(--border, #e2e8f0)";
  refresh.style.borderRadius = "0.6rem";
  refresh.style.padding = "0.5rem 0.8rem";
  refresh.style.background = "var(--panel-soft, #f8fafc)";
  refresh.style.color = "var(--ink, #0f172a)";
  refresh.style.cursor = "pointer";

  const analyze = document.createElement("button");
  analyze.textContent = "Load Analysis";
  analyze.style.border = "1px solid #0ea5a4";
  analyze.style.borderRadius = "0.6rem";
  analyze.style.padding = "0.5rem 0.8rem";
  analyze.style.background = "var(--action-bg, #0f766e)";
  analyze.style.borderColor = "var(--action-border, #0ea5a4)";
  analyze.style.color = "var(--action-ink, white)";
  analyze.style.cursor = "pointer";

  controls.appendChild(jobSelect);
  controls.appendChild(refresh);
  controls.appendChild(analyze);

  const status = document.createElement("div");
  status.style.minHeight = "1.2rem";

  const viewer = createDockingMolstarViewer({
    title: "3D Pose Viewer (Mol*)",
    description: "Select a pose file to visualize it with the receptor. Receptor display can be toggled.",
  });
  viewer.panel.style.display = "none";

  const results = document.createElement("div");
  results.style.display = "grid";
  results.style.gap = "0.8rem";

  const loadJobs = async () => {
    status.style.color = "#334155";
    status.textContent = "Loading jobs...";
    try {
      const data = await fetchJson("/api/v1/ext/docking/unidock/jobs");
      const items = data.items || [];
      jobSelect.replaceChildren();
      items.forEach((job) => {
        const option = document.createElement("option");
        option.value = job.job_id;
        option.textContent = formatJobOptionLabel(job);
        jobSelect.appendChild(option);
      });
      status.textContent = items.length ? "" : "No UniDock jobs found.";
    } catch (err) {
      status.style.color = "#b91c1c";
      status.textContent = `Failed to load jobs: ${err.message || err}`;
    }
  };

  const renderAnalysis = async (payload) => {
    results.replaceChildren();
    const normalizeLigandKey = (value) => {
      const text = String(value || "").trim().toLowerCase();
      if (!text) return "";
      return text
        .replace(/^.*[\\/]/, "")
        .replace(/\.(sdf|pdbqt|pdb)$/i, "")
        .replace(/_out$/i, "")
        .trim();
    };
    const scoreRows = Array.isArray(payload.score_rows) ? payload.score_rows : [];
    const sequenceRows = scoreRows
      .map((entry, idx) => ({
        id: `row-${idx}`,
        name: entry.ligand || `Ligand ${idx + 1}`,
        complexUrl: entry.ligand_complex_url ? `${basePath()}${entry.ligand_complex_url}` : null,
        url: entry.ligand_pose_url ? `${basePath()}${entry.ligand_pose_url}` : null,
        noHUrl: entry.ligand_pose_url ? `${basePath()}${entry.ligand_pose_url}` : null,
        format: "sdf",
        surroundingsUrl: entry.ligand_surroundings_url
          ? `${basePath()}${entry.ligand_surroundings_url}`
          : null,
      }))
      .filter((item) => Boolean(item.complexUrl || item.url));

    const poseItems = (payload.pose_files || []).map((item, idx) => {
      const ligandKey = normalizeLigandKey(item.name);
      return {
        id: `pose-${idx}`,
        ...item,
        ligandKey,
        url: `${basePath()}${item.viewer_url || item.url}`,
        noHUrl: item.viewer_url ? `${basePath()}${item.viewer_url}` : `${basePath()}${item.url}`,
        rawUrl: item.url ? `${basePath()}${item.url}` : null,
        complexUrl: item.complex_url ? `${basePath()}${item.complex_url}` : null,
        surroundingsUrl: item.surroundings_url ? `${basePath()}${item.surroundings_url}` : null,
      };
    });

    viewer.panel.style.display = "grid";
    viewer.setDataset({
      receptorFile: payload.receptor_file
        ? {
            ...payload.receptor_file,
            url: `${basePath()}${payload.receptor_file.url}`,
          }
        : null,
      poseFiles: poseItems,
    });
    viewer.setPoseSequence(sequenceRows);

    const summaryCard = document.createElement("div");
    summaryCard.style.border = "1px solid var(--border, #e2e8f0)";
    summaryCard.style.borderRadius = "0.6rem";
    summaryCard.style.padding = "0.8rem";
    summaryCard.style.background = "var(--card, #ffffff)";

    const head = document.createElement("div");
    head.style.fontWeight = "600";
    head.textContent = `Job ${payload.job_id}`;
    summaryCard.appendChild(head);

    if (payload.best_scores_csv_url) {
      const link = document.createElement("a");
      link.href = `${basePath()}${payload.best_scores_csv_url}`;
      link.textContent = "Download best_scores.csv";
      link.style.display = "inline-block";
      link.style.marginTop = "0.4rem";
      summaryCard.appendChild(link);
    }

    const scoreWrap = document.createElement("div");
    scoreWrap.style.marginTop = "0.8rem";
    scoreWrap.style.border = "1px solid var(--border, #e2e8f0)";
    scoreWrap.style.borderRadius = "0.6rem";
    scoreWrap.style.padding = "0.7rem";
    scoreWrap.style.display = "grid";
    scoreWrap.style.gap = "0.6rem";

    const rows = scoreRows;
    const state = {
      query: "",
      sortBy: "score_asc",
      page: 1,
      pageSize: 25,
    };

    const controls = document.createElement("div");
    controls.style.display = "flex";
    controls.style.gap = "0.5rem";
    controls.style.flexWrap = "wrap";
    controls.style.alignItems = "center";

    const search = document.createElement("input");
    search.type = "search";
    search.placeholder = "Search ligand name";
    search.style.minWidth = "16rem";
    search.style.padding = "0.4rem 0.55rem";
    search.style.border = "1px solid var(--border, #cbd5e1)";
    search.style.borderRadius = "0.45rem";
    search.style.background = "var(--input-bg, #ffffff)";
    search.style.color = "var(--ink, #0f172a)";

    const sort = document.createElement("select");
    [
      { value: "score_asc", label: "Score: low to high" },
      { value: "score_desc", label: "Score: high to low" },
      { value: "ligand_asc", label: "Ligand: A to Z" },
      { value: "ligand_desc", label: "Ligand: Z to A" },
    ].forEach((item) => {
      const option = document.createElement("option");
      option.value = item.value;
      option.textContent = item.label;
      sort.appendChild(option);
    });
    sort.style.padding = "0.4rem 0.55rem";
    sort.style.border = "1px solid var(--border, #cbd5e1)";
    sort.style.borderRadius = "0.45rem";
    sort.style.background = "var(--input-bg, #ffffff)";
    sort.style.color = "var(--ink, #0f172a)";

    const pageSize = document.createElement("select");
    [25, 50, 100, 250].forEach((size) => {
      const option = document.createElement("option");
      option.value = String(size);
      option.textContent = `${size}/page`;
      pageSize.appendChild(option);
    });
    pageSize.style.padding = "0.4rem 0.55rem";
    pageSize.style.border = "1px solid var(--border, #cbd5e1)";
    pageSize.style.borderRadius = "0.45rem";
    pageSize.style.background = "var(--input-bg, #ffffff)";
    pageSize.style.color = "var(--ink, #0f172a)";

    controls.appendChild(search);
    controls.appendChild(sort);
    controls.appendChild(pageSize);
    scoreWrap.appendChild(controls);

    const scoreTableWrap = document.createElement("div");
    scoreTableWrap.style.overflowX = "auto";
    scoreTableWrap.style.border = "1px solid var(--border, #e2e8f0)";
    scoreTableWrap.style.borderRadius = "0.5rem";
    const scoreTable = document.createElement("table");
    scoreTable.style.width = "100%";
    scoreTable.style.borderCollapse = "collapse";
    scoreTable.style.fontSize = "0.92rem";
    scoreTableWrap.appendChild(scoreTable);
    scoreWrap.appendChild(scoreTableWrap);

    const pager = document.createElement("div");
    pager.style.display = "flex";
    pager.style.gap = "0.5rem";
    pager.style.alignItems = "center";
    const prev = document.createElement("button");
    prev.type = "button";
    prev.textContent = "Prev";
    const next = document.createElement("button");
    next.type = "button";
    next.textContent = "Next";
    [prev, next].forEach((btn) => {
      btn.style.padding = "0.35rem 0.6rem";
      btn.style.border = "1px solid var(--border, #cbd5e1)";
      btn.style.borderRadius = "0.45rem";
      btn.style.background = "var(--input-bg, #ffffff)";
      btn.style.color = "var(--ink, #0f172a)";
      btn.style.cursor = "pointer";
    });
    const pageInfo = document.createElement("span");
    pageInfo.style.color = "var(--muted, #64748b)";
    pager.appendChild(prev);
    pager.appendChild(next);
    pager.appendChild(pageInfo);
    scoreWrap.appendChild(pager);

    const parseScore = (value) => {
      const numeric = Number.parseFloat(String(value));
      return Number.isFinite(numeric) ? numeric : null;
    };

    const applyRows = () => {
      const query = state.query.toLowerCase();
      const filtered = rows.filter((entry) => String(entry.ligand || "").toLowerCase().includes(query));
      const sorted = [...filtered];
      sorted.sort((a, b) => {
        if (state.sortBy === "ligand_asc") return String(a.ligand || "").localeCompare(String(b.ligand || ""));
        if (state.sortBy === "ligand_desc") return String(b.ligand || "").localeCompare(String(a.ligand || ""));
        const aScore = parseScore(a.best_score);
        const bScore = parseScore(b.best_score);
        if (aScore === null && bScore === null) return 0;
        if (aScore === null) return 1;
        if (bScore === null) return -1;
        return state.sortBy === "score_desc" ? bScore - aScore : aScore - bScore;
      });

      const totalPages = Math.max(1, Math.ceil(sorted.length / state.pageSize));
      state.page = Math.max(1, Math.min(state.page, totalPages));
      const start = (state.page - 1) * state.pageSize;
      const end = start + state.pageSize;
      const pageRows = sorted.slice(start, end);

      scoreTable.replaceChildren();
      const headerRow = document.createElement("tr");
      ["Ligand", "Best Score"].forEach((title) => {
        const th = document.createElement("th");
        th.textContent = title;
        th.style.textAlign = "left";
        th.style.padding = "0.55rem 0.65rem";
        th.style.borderBottom = "1px solid var(--border, #e2e8f0)";
        th.style.background = "var(--panel-soft, #f8fafc)";
        th.style.color = "var(--ink, #0f172a)";
        headerRow.appendChild(th);
      });
      scoreTable.appendChild(headerRow);

      if (!pageRows.length) {
        const tr = document.createElement("tr");
        const td = document.createElement("td");
        td.colSpan = 2;
        td.textContent = rows.length ? "No rows match the current filter." : "No ligand scores available.";
        td.style.padding = "0.65rem";
        td.style.color = "var(--muted, #64748b)";
        tr.appendChild(td);
        scoreTable.appendChild(tr);
      } else {
        pageRows.forEach((entry) => {
          const tr = document.createElement("tr");
          const absoluteIndex = rows.indexOf(entry);
          const ligandPoseUrl = entry.ligand_pose_url ? `${basePath()}${entry.ligand_pose_url}` : null;
          const ligandSurroundingsUrl = entry.ligand_surroundings_url
            ? `${basePath()}${entry.ligand_surroundings_url}`
            : null;
          if (ligandPoseUrl) {
            tr.style.cursor = "pointer";
            tr.title = "Click to load this ligand in the viewer";
            tr.onclick = async () => {
              const selected = await viewer.selectSequenceById(`row-${absoluteIndex}`, { autoLoad: true });
              if (!selected) {
                await viewer.loadAdhocPose({
                  name: entry.ligand || "Selected ligand",
                format: "sdf",
                url: ligandPoseUrl,
                noHUrl: ligandPoseUrl,
                complexUrl: entry.ligand_complex_url ? `${basePath()}${entry.ligand_complex_url}` : null,
                surroundingsUrl: ligandSurroundingsUrl,
              });
              }
            };
          }
          [entry.ligand || "-", entry.best_score ?? "NA"].forEach((value) => {
            const td = document.createElement("td");
            td.textContent = String(value);
            td.style.padding = "0.5rem 0.65rem";
            td.style.borderBottom = "1px solid var(--border, #e2e8f0)";
            td.style.color = "var(--ink, #0f172a)";
            tr.appendChild(td);
          });
          scoreTable.appendChild(tr);
        });
      }
      pageInfo.textContent = `Page ${state.page}/${totalPages} (${sorted.length} rows)`;
      prev.disabled = state.page <= 1;
      next.disabled = state.page >= totalPages;
    };

    search.oninput = () => {
      state.query = search.value || "";
      state.page = 1;
      applyRows();
    };
    sort.onchange = () => {
      state.sortBy = sort.value || "score_asc";
      state.page = 1;
      applyRows();
    };
    pageSize.onchange = () => {
      state.pageSize = Number.parseInt(pageSize.value, 10) || 25;
      state.page = 1;
      applyRows();
    };
    prev.onclick = () => {
      state.page -= 1;
      applyRows();
    };
    next.onclick = () => {
      state.page += 1;
      applyRows();
    };
    applyRows();
    summaryCard.appendChild(scoreWrap);

    const posesCard = document.createElement("div");
    posesCard.style.border = "1px solid var(--border, #e2e8f0)";
    posesCard.style.borderRadius = "0.6rem";
    posesCard.style.padding = "0.8rem";
    posesCard.style.background = "var(--card, #ffffff)";

    const posesTitle = document.createElement("div");
    posesTitle.textContent = "Pose Files";
    posesTitle.style.fontWeight = "600";
    posesCard.appendChild(posesTitle);

    const list = document.createElement("div");
    list.style.display = "grid";
    list.style.gap = "0.35rem";
    list.style.marginTop = "0.6rem";

    (payload.pose_files || []).forEach((item) => {
      const link = document.createElement("a");
      link.href = `${basePath()}${item.url}`;
      link.textContent = item.name;
      list.appendChild(link);
    });
    if (!payload.pose_files || !payload.pose_files.length) {
      const empty = document.createElement("div");
      empty.textContent = "No pose files found.";
      empty.style.color = "var(--muted, #64748b)";
      list.appendChild(empty);
    }
    posesCard.appendChild(list);

    results.appendChild(summaryCard);
    results.appendChild(posesCard);
  };

  analyze.onclick = async () => {
    if (!jobSelect.value) {
      status.style.color = "#b91c1c";
      status.textContent = "Select a job first.";
      return;
    }
    status.style.color = "#334155";
    status.textContent = "Loading analysis...";
    try {
      const payload = await fetchJson(`/api/v1/ext/docking/unidock/analysis/${jobSelect.value}`);
      renderAnalysis(payload);
      status.textContent = "";
    } catch (err) {
      status.style.color = "#b91c1c";
      status.textContent = `Analysis failed: ${err.message || err}`;
      viewer.panel.style.display = "none";
    }
  };

  refresh.onclick = loadJobs;
  jobSelect.onchange = () => {
    viewer.panel.style.display = "none";
  };

  container.appendChild(controls);
  container.appendChild(status);
  container.appendChild(viewer.panel);
  container.appendChild(results);
  loadJobs();
  return container;
};

const buildUniDockPanel = () => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";

  const tabs = document.createElement("div");
  tabs.style.display = "flex";
  tabs.style.gap = "0.6rem";
  tabs.style.flexWrap = "wrap";
  tabs.style.borderBottom = "1px solid #e2e8f0";
  tabs.style.paddingBottom = "0.5rem";

  const content = document.createElement("div");
  const runPanel = buildRunPanel();
  const analysisPanel = buildAnalysisPanel();

  const runButton = document.createElement("button");
  runButton.textContent = "Run";
  const analysisButton = document.createElement("button");
  analysisButton.textContent = "Analysis";

  [runButton, analysisButton].forEach((btn) => {
    btn.style.border = "1px solid #e2e8f0";
    btn.style.borderRadius = "0.2rem 0.2rem 0 0";
    btn.style.padding = "0.5rem 1rem";
    btn.style.cursor = "pointer";
    btn.style.background = "transparent";
  });

  const setActive = (panel, button) => {
    [runButton, analysisButton].forEach((btn) => {
      btn.style.borderColor = "var(--tab-border, #e2e8f0)";
      btn.style.color = "var(--tab-ink, #0f172a)";
      btn.style.borderBottom = "2px solid transparent";
    });
    button.style.borderColor = "var(--tab-active-border, #0ea5a4)";
    button.style.color = "var(--tab-active-ink, #0f766e)";
    button.style.borderBottom = "2px solid var(--tab-active-border, #0ea5a4)";
    content.replaceChildren(panel);
  };

  runButton.onclick = () => setActive(runPanel, runButton);
  analysisButton.onclick = () => setActive(analysisPanel, analysisButton);

  tabs.appendChild(runButton);
  tabs.appendChild(analysisButton);
  setActive(runPanel, runButton);

  container.appendChild(tabs);
  container.appendChild(content);
  return container;
};

export { buildUniDockPanel };
