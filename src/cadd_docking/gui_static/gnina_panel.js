import {
  backendSection,
  checkbox,
  collapsible,
  createPathOrFileInput,
  field,
  formatJobOptionLabel,
  input,
  numberInput,
  row,
  select,
  stepSection,
  submitBar,
  textarea,
  toolHero,
} from "../../assets/plugin_uikit.js";
import { createDockingMolstarViewer } from "../../assets/molstar_viewer.js";
import {
  basePath,
  buildScoreTableCard,
  buildTabbedPanel,
  createAnalysisControls,
  fetchJson,
} from "./common.js";

const buildGninaRunPanel = () => {
  const root = document.createElement("div");
  root.style.display = "grid";
  root.style.gap = "1rem";

  const hero = toolHero("gnina", "Configure and submit gnina docking jobs with local or Slurm backends.");

  const receptorPicker = createPathOrFileInput(".pdb,.pdbqt", {
    pathPlaceholder: "/shared/path/protein.pdbqt",
  });
  const flexPicker = createPathOrFileInput(".pdbqt", {
    pathPlaceholder: "/shared/path/flex.pdbqt",
  });
  const singleLigandPicker = createPathOrFileInput(".sdf,.mol2,.pdb,.pdbqt", {
    pathPlaceholder: "/shared/path/ligand.sdf",
  });
  const autoboxLigandPicker = createPathOrFileInput(".sdf,.mol2,.pdb,.pdbqt", {
    pathPlaceholder: "/shared/path/reference_ligand.sdf",
  });
  const flexdistLigandPicker = createPathOrFileInput(".sdf,.mol2,.pdb,.pdbqt", {
    pathPlaceholder: "/shared/path/flexdist_ligand.sdf",
  });
  const cnnModelPicker = createPathOrFileInput(".pt,.pth,.bin,.model", {
    pathPlaceholder: "/shared/path/model.pt",
  });

  const gninaExecutable = input("text", "gnina");
  gninaExecutable.value = "gnina";
  const ligandPaths = textarea(`/shared/path/lig1.sdf
/shared/path/lig2.sdf`);
  const sourceMode = select([
    { value: "single", label: "Single ligand file" },
    { value: "list", label: "Ligand path list" },
  ]);
  const searchMode = select([
    { value: "autobox", label: "Autobox from reference ligand" },
    { value: "manual", label: "Manual center/size box" },
  ]);

  const centerX = numberInput("");
  const centerY = numberInput("");
  const centerZ = numberInput("");
  const sizeX = numberInput("");
  const sizeY = numberInput("");
  const sizeZ = numberInput("");
  const autoboxAdd = numberInput("");
  const autoboxExtend = numberInput("");

  const flexres = textarea(`A:194
A:244
A:252`);
  const flexdist = numberInput("");
  const flexLimit = numberInput("");
  const flexMax = numberInput("");

  const scoring = select([
    { value: "", label: "gnina default" },
    { value: "dkoes_fast", label: "dkoes_fast" },
    { value: "ad4_scoring", label: "ad4_scoring" },
    { value: "dkoes_scoring", label: "dkoes_scoring" },
    { value: "dkoes_scoring_old", label: "dkoes_scoring_old" },
    { value: "vina", label: "vina" },
    { value: "vinardo", label: "vinardo" },
  ]);
  const cnnScoring = select([
    { value: "", label: "gnina default" },
    { value: "none", label: "none" },
    { value: "rescore", label: "rescore" },
    { value: "refinement", label: "refinement" },
    { value: "metrorescore", label: "metrorescore" },
    { value: "metrorefine", label: "metrorefine" },
    { value: "all", label: "all" },
  ]);
  const cnn = input("text", "");
  const scoreOnly = checkbox(false);
  const localOnly = checkbox(false);
  const minimize = checkbox(false);
  const randomizeOnly = checkbox(false);
  const exhaustiveness = numberInput("");
  const numModes = numberInput("");
  const minRmsdFilter = numberInput("");
  const cpu = numberInput("");
  const seed = numberInput("");
  const addHydrogens = select([
    { value: "", label: "gnina default" },
    { value: "on", label: "on" },
    { value: "off", label: "off" },
  ]);
  const device = numberInput("");
  const noGpu = checkbox(false);
  const poseSortOrder = select([
    { value: "", label: "gnina default" },
    { value: "CNNscore", label: "CNNscore" },
    { value: "CNNaffinity", label: "CNNaffinity" },
    { value: "Energy", label: "Energy" },
  ]);

  const outputFormat = select(["sdf", "pdbqt"]);
  const outputDirName = input("text", "docked_out");
  outputDirName.value = "docked_out";
  const flexOutputDirName = input("text", "flex_receptor_out");
  flexOutputDirName.value = "flex_receptor_out";
  const flexibleComplexOutputDirName = input("text", "flexible_complexes");
  flexibleComplexOutputDirName.value = "flexible_complexes";
  const flexibleComplexLigandResname = input("text", "LIG");
  flexibleComplexLigandResname.value = "LIG";
  const gninaLogDirName = input("text", "gnina_logs");
  gninaLogDirName.value = "gnina_logs";
  const writeFlexReceptorOutput = checkbox(true);
  const writeFlexibleComplexes = checkbox(true);
  const keepTemporaryFiles = checkbox(false);
  const logSyncInterval = input("number", "30");
  logSyncInterval.value = "30";
  logSyncInterval.min = "1";
  logSyncInterval.max = "3600";
  const resultSyncInterval = input("number", "5");
  resultSyncInterval.value = "5";
  resultSyncInterval.min = "1";
  resultSyncInterval.max = "3600";
  const extraArgs = textarea("extra gnina args, one line or shell-style arg string per line");

  const singleSourceRow = row([
    field("Single ligand", singleLigandPicker.wrap, {
      required: true,
      tip: "Single ligand file. Multi-structure SDF is also supported.",
    }),
  ]);
  const listSourceRow = row([
    field("Ligand paths (one per line)", ligandPaths, {
      required: true,
      tip: "Provide one absolute or shared-access path per line.",
    }),
  ]);
  const setSourceMode = () => {
    const mode = sourceMode.value;
    singleSourceRow.style.display = mode === "single" ? "grid" : "none";
    listSourceRow.style.display = mode === "list" ? "grid" : "none";
  };
  sourceMode.onchange = setSourceMode;

  const autoboxRow = row([
    field("Autobox ligand", autoboxLigandPicker.wrap, {
      required: true,
      tip: "Reference ligand used for gnina --autobox_ligand.",
    }),
    field("Autobox add (optional)", autoboxAdd),
    field("Autobox extend (optional)", autoboxExtend),
  ]);
  const manualBoxRow = row([
    field("Center X", centerX, { required: true }),
    field("Center Y", centerY, { required: true }),
    field("Center Z", centerZ, { required: true }),
    field("Size X", sizeX, { required: true }),
    field("Size Y", sizeY, { required: true }),
    field("Size Z", sizeZ, { required: true }),
  ]);
  const setSearchMode = () => {
    const mode = searchMode.value;
    autoboxRow.style.display = mode === "autobox" ? "grid" : "none";
    manualBoxRow.style.display = mode === "manual" ? "grid" : "none";
  };
  searchMode.onchange = setSearchMode;

  const syncExclusiveModes = (active) => {
    if (!active.checked) return;
    [scoreOnly, localOnly, randomizeOnly].forEach((item) => {
      if (item !== active) item.checked = false;
    });
  };
  scoreOnly.onchange = () => syncExclusiveModes(scoreOnly);
  localOnly.onchange = () => syncExclusiveModes(localOnly);
  randomizeOnly.onchange = () => syncExclusiveModes(randomizeOnly);

  const inputStep = stepSection(1, "Inputs", "Choose receptor, ligand source, and docking box setup.");
  const receptorBlock = collapsible("Receptor", true);
  receptorBlock.body.appendChild(
    row([
      field("Receptor structure", receptorPicker.wrap, {
        required: true,
        tip: "Rigid receptor input. PDBQT is preferred; PDB also works.",
      }),
      field("Flexible receptor file (optional)", flexPicker.wrap, {
        tip: "Optional pre-defined flexible side chains PDBQT for --flex.",
      }),
    ])
  );

  const ligandsBlock = collapsible("Ligands", true);
  ligandsBlock.body.appendChild(
    row([
      field("Ligand source mode", sourceMode, {
        required: true,
        tip: "Choose either one ligand file or a path list.",
      }),
    ])
  );
  ligandsBlock.body.appendChild(singleSourceRow);
  ligandsBlock.body.appendChild(listSourceRow);

  const searchBlock = collapsible("Search Space", true);
  searchBlock.body.appendChild(
    row([
      field("Search mode", searchMode, {
        required: true,
        tip: "Use a reference ligand for autoboxing or specify the manual box directly.",
      }),
    ])
  );
  searchBlock.body.appendChild(autoboxRow);
  searchBlock.body.appendChild(manualBoxRow);

  inputStep.body.appendChild(receptorBlock.details);
  inputStep.body.appendChild(ligandsBlock.details);
  inputStep.body.appendChild(searchBlock.details);

  const dockingStep = stepSection(2, "Docking Parameters", "Configure gnina flexibility, scoring, and outputs.");
  dockingStep.body.appendChild(
    row([
      field("gnina executable", gninaExecutable, {
        tip: "Executable name or full path. Defaults to gnina.",
      }),
      field("Scoring", scoring),
      field("CNN scoring", cnnScoring),
      field("CNN model name (optional)", cnn),
      field("CNN model file (optional)", cnnModelPicker.wrap),
    ])
  );
  dockingStep.body.appendChild(
    row([
      field("Flex residues (one per line)", flexres, {
        tip: "Optional residues for --flexres. Leave empty when using a flex file.",
      }),
      field("Flexdist ligand (optional)", flexdistLigandPicker.wrap),
      field("Flexdist (optional)", flexdist),
      field("Flex limit (optional)", flexLimit),
      field("Flex max (optional)", flexMax),
    ])
  );
  dockingStep.body.appendChild(
    row([
      field("Exhaustiveness (optional)", exhaustiveness),
      field("Num modes (optional)", numModes),
      field("Min RMSD filter (optional)", minRmsdFilter),
      field("CPU (optional)", cpu),
      field("Seed (optional)", seed),
      field("Device (optional)", device),
    ])
  );
  dockingStep.body.appendChild(
    row([
      field("Add hydrogens", addHydrogens),
      field("Pose sort order", poseSortOrder),
      field("Output format", outputFormat),
      field("Output dir name", outputDirName),
      field("Flex output dir", flexOutputDirName),
      field("Complex output dir", flexibleComplexOutputDirName),
      field("gnina log dir", gninaLogDirName),
    ])
  );
  dockingStep.body.appendChild(
    row([
      field("Complex ligand resname", flexibleComplexLigandResname),
      field("Log sync interval (s)", logSyncInterval),
      field("Result retry interval (s)", resultSyncInterval),
    ])
  );
  dockingStep.body.appendChild(
    row([
      field("Score only", scoreOnly),
      field("Local only", localOnly),
      field("Minimize", minimize),
      field("Randomize only", randomizeOnly),
      field("Disable GPU", noGpu),
      field("Write flex output", writeFlexReceptorOutput),
      field("Write flexible complexes", writeFlexibleComplexes),
      field("Keep temporary files", keepTemporaryFiles),
    ])
  );
  dockingStep.body.appendChild(field("Extra gnina args", extraArgs));

  const runtimeStep = backendSection();
  const actions = submitBar("Submit gnina Job");

  const loadBackends = async () => {
    actions.setStatus("Detecting backends...");
    try {
      const data = await fetchJson("/api/v1/ext/docking/gnina/backends");
      runtimeStep.setBackends(data.available || ["local"], data.default || "local");
      actions.setStatus("");
    } catch (err) {
      actions.setStatus(`Backend detection failed: ${err.message || err}`, "error");
    }
  };

  const appendBool = (formData, key, value) => {
    formData.append(key, value.checked ? "true" : "false");
  };

  actions.button.onclick = async () => {
    try {
      actions.setBusy(true);
      if (!receptorPicker.hasSelection()) {
        throw new Error("Receptor input is required.");
      }
      if (sourceMode.value === "single" && !singleLigandPicker.hasSelection()) {
        throw new Error("Single ligand input is required for single mode.");
      }
      if (sourceMode.value === "list" && !String(ligandPaths.value || "").trim()) {
        throw new Error("Ligand path list is required for list mode.");
      }
      if (searchMode.value === "autobox" && !autoboxLigandPicker.hasSelection()) {
        throw new Error("Autobox ligand is required in autobox mode.");
      }
      if (searchMode.value === "manual") {
        const requiredManual = [centerX, centerY, centerZ, sizeX, sizeY, sizeZ];
        if (requiredManual.some((item) => !String(item.value || "").trim())) {
          throw new Error("Manual search box requires center and size values.");
        }
      }

      const formData = new FormData();
      receptorPicker.appendToFormData(formData, "receptor_file", "receptor_path");
      flexPicker.appendToFormData(formData, "flex_file", "flex_path");
      if (sourceMode.value === "single") {
        singleLigandPicker.appendToFormData(formData, "single_ligand_file", "single_ligand_path");
      } else {
        formData.append("ligand_paths", ligandPaths.value || "");
      }

      formData.append("search_mode", searchMode.value || "autobox");
      if (searchMode.value === "autobox") {
        autoboxLigandPicker.appendToFormData(formData, "autobox_ligand_file", "autobox_ligand_path");
      } else {
        formData.append("center_x", centerX.value || "");
        formData.append("center_y", centerY.value || "");
        formData.append("center_z", centerZ.value || "");
        formData.append("size_x", sizeX.value || "");
        formData.append("size_y", sizeY.value || "");
        formData.append("size_z", sizeZ.value || "");
      }

      flexdistLigandPicker.appendToFormData(formData, "flexdist_ligand_file", "flexdist_ligand_path");
      cnnModelPicker.appendToFormData(formData, "cnn_model_file", "cnn_model_path");

      formData.append("backend", runtimeStep.backendSelect.value || "local");
      formData.append("job_name", runtimeStep.jobName.value || "");
      formData.append("gnina_executable", gninaExecutable.value || "gnina");
      formData.append("autobox_add", autoboxAdd.value || "");
      formData.append("autobox_extend", autoboxExtend.value || "");
      formData.append("flexres", flexres.value || "");
      formData.append("flexdist", flexdist.value || "");
      formData.append("flex_limit", flexLimit.value || "");
      formData.append("flex_max", flexMax.value || "");
      formData.append("scoring", scoring.value || "");
      formData.append("cnn_scoring", cnnScoring.value || "");
      formData.append("cnn", cnn.value || "");
      formData.append("exhaustiveness", exhaustiveness.value || "");
      formData.append("num_modes", numModes.value || "");
      formData.append("min_rmsd_filter", minRmsdFilter.value || "");
      formData.append("cpu", cpu.value || "");
      formData.append("seed", seed.value || "");
      formData.append("add_hydrogens", addHydrogens.value || "");
      formData.append("device", device.value || "");
      formData.append("pose_sort_order", poseSortOrder.value || "");
      formData.append("output_format", outputFormat.value || "sdf");
      formData.append("output_dir_name", outputDirName.value || "docked_out");
      formData.append("flex_output_dir_name", flexOutputDirName.value || "flex_receptor_out");
      formData.append(
        "flexible_complex_output_dir_name",
        flexibleComplexOutputDirName.value || "flexible_complexes"
      );
      formData.append("flexible_complex_ligand_resname", flexibleComplexLigandResname.value || "LIG");
      formData.append("gnina_log_dir_name", gninaLogDirName.value || "gnina_logs");
      formData.append("log_sync_interval_seconds", logSyncInterval.value || "30");
      formData.append("result_sync_interval_seconds", resultSyncInterval.value || "5");
      formData.append("extra_gnina_args", extraArgs.value || "");

      appendBool(formData, "score_only", scoreOnly);
      appendBool(formData, "local_only", localOnly);
      appendBool(formData, "minimize", minimize);
      appendBool(formData, "randomize_only", randomizeOnly);
      appendBool(formData, "no_gpu", noGpu);
      appendBool(formData, "write_flex_receptor_output", writeFlexReceptorOutput);
      appendBool(formData, "write_flexible_complexes", writeFlexibleComplexes);
      appendBool(formData, "keep_temporary_files", keepTemporaryFiles);

      formData.append("slurm_partition", runtimeStep.slurm.partition.value || "");
      formData.append("slurm_time", runtimeStep.slurm.time.value || "");
      formData.append("slurm_account", runtimeStep.slurm.account.value || "");
      formData.append("slurm_nodes", String(Number(runtimeStep.slurm.nodes.value || 1)));
      formData.append("slurm_ntasks", String(Number(runtimeStep.slurm.ntasks.value || 1)));
      formData.append("slurm_cpus_per_task", String(Number(runtimeStep.slurm.cpusPerTask.value || 1)));
      formData.append("sbatch_options", runtimeStep.slurm.sbatchOptions.value || "");
      formData.append("slurm_setup_commands", runtimeStep.slurm.setupCommands.value || "");
      runtimeStep.slurm.envPackFile.appendToFormData(formData, "slurm_env_pack_file", "slurm_env_pack_path");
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
      const response = await fetch(`${basePath()}/api/v1/ext/docking/gnina/run-upload`, {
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
  setSearchMode();
  loadBackends();
  return root;
};

const buildGninaAnalysisPanel = () => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";

  const { controls, jobSelect, refresh, analyze, status } = createAnalysisControls();

  const viewer = createDockingMolstarViewer({
    title: "3D Pose Viewer (Mol*)",
    description: "Inspect gnina receptor and docked ligand poses.",
  });
  viewer.panel.style.display = "none";

  const results = document.createElement("div");
  results.style.display = "grid";
  results.style.gap = "0.8rem";

  const loadJobs = async () => {
    status.style.color = "#334155";
    status.textContent = "Loading jobs...";
    try {
      const data = await fetchJson("/api/v1/ext/docking/gnina/jobs");
      const items = data.items || [];
      jobSelect.replaceChildren();
      items.forEach((job) => {
        const option = document.createElement("option");
        option.value = job.job_id;
        option.textContent = formatJobOptionLabel(job);
        jobSelect.appendChild(option);
      });
      status.textContent = items.length ? "" : "No gnina jobs found.";
    } catch (err) {
      status.style.color = "#b91c1c";
      status.textContent = `Failed to load jobs: ${err.message || err}`;
    }
  };

  const buildLinkCard = (titleText, items, emptyText = "No files found.") => {
    const card = document.createElement("div");
    card.style.border = "1px solid var(--border, #e2e8f0)";
    card.style.borderRadius = "0.6rem";
    card.style.padding = "0.8rem";
    card.style.background = "var(--card, #ffffff)";

    const title = document.createElement("div");
    title.textContent = titleText;
    title.style.fontWeight = "600";
    card.appendChild(title);

    const list = document.createElement("div");
    list.style.display = "grid";
    list.style.gap = "0.35rem";
    list.style.marginTop = "0.6rem";
    (items || []).forEach((item) => {
      const link = document.createElement("a");
      link.href = `${basePath()}${item.url}`;
      link.textContent = item.name;
      list.appendChild(link);
    });
    if (!items || !items.length) {
      const empty = document.createElement("div");
      empty.textContent = emptyText;
      empty.style.color = "var(--muted, #64748b)";
      list.appendChild(empty);
    }
    card.appendChild(list);
    return card;
  };

  const renderAnalysis = (payload) => {
    results.replaceChildren();
    const poseItems = (payload.pose_files || []).map((item, idx) => ({
      id: `pose-${idx}`,
      ...item,
      url: `${basePath()}${item.url}`,
      noHUrl: item.viewer_url ? `${basePath()}${item.viewer_url}` : `${basePath()}${item.url}`,
      rawUrl: `${basePath()}${item.url}`,
      complexUrl: item.complex_url ? `${basePath()}${item.complex_url}` : null,
    }));
    const poseByPath = new Map();
    poseItems.forEach((item) => {
      if (item.path) poseByPath.set(String(item.path), item);
    });

    if (poseItems.length || payload.receptor_file) {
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
    } else {
      viewer.panel.style.display = "none";
    }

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

    const scoreRows = Array.isArray(payload.score_rows) ? payload.score_rows : [];
    const sequenceRows = scoreRows
      .map((entry, idx) => {
        const linkedPose = poseByPath.get(String(entry.pose_file || ""));
        if (!linkedPose) return null;
        return {
          id: `row-${idx}`,
          name: entry.ligand || linkedPose.name || `Ligand ${idx + 1}`,
          url: linkedPose.url,
          noHUrl: linkedPose.noHUrl || linkedPose.url,
          complexUrl: linkedPose.complexUrl || null,
          format: linkedPose.format || "sdf",
        };
      })
      .filter((item) => Boolean(item));
    viewer.setPoseSequence(sequenceRows);

    const scoreWrap = buildScoreTableCard({
      rows: scoreRows,
      onRowClick: async (entry) => {
        const absoluteIndex = scoreRows.indexOf(entry);
        const linkedPose = poseByPath.get(String(entry.pose_file || ""));
        if (!linkedPose) return;
        const selected = await viewer.selectSequenceById(`row-${absoluteIndex}`, { autoLoad: true });
        if (!selected) {
          await viewer.selectPoseById(linkedPose.id, { autoLoad: true });
        }
      },
    });
    summaryCard.appendChild(scoreWrap);

    results.appendChild(summaryCard);
    results.appendChild(buildLinkCard("Pose Files", payload.pose_files, "No pose files found."));
    results.appendChild(
      buildLinkCard("Flexible Receptor Files", payload.flex_pose_files, "No flexible receptor files found.")
    );
    results.appendChild(
      buildLinkCard("Flexible Complex Files", payload.flexible_complex_files, "No flexible complex files found.")
    );
    results.appendChild(
      buildLinkCard("Flexible Protein Files", payload.flexible_protein_files, "No flexible protein files found.")
    );
    results.appendChild(
      buildLinkCard(
        "Flexible Ligand Pose Files",
        payload.flexible_ligand_pose_files,
        "No flexible ligand pose files found."
      )
    );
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
      const payload = await fetchJson(`/api/v1/ext/docking/gnina/analysis/${jobSelect.value}`);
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

const buildGninaPanel = () => {
  return buildTabbedPanel({
    tabs: [
      { label: "Run", panel: buildGninaRunPanel() },
      { label: "Analysis", panel: buildGninaAnalysisPanel() },
    ],
  });
};

export { buildGninaPanel };
