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

const buildIDockYaRunPanel = () => {
  const root = document.createElement("div");
  root.style.display = "grid";
  root.style.gap = "1rem";

  const hero = toolHero("iDockYa", "Configure and submit OpenChemLib iDockYa docking jobs.");
  const receptorPicker = createPathOrFileInput(".sdf,.pdb,.pdbqt,.mol2,.mol", {
    pathPlaceholder: "/shared/path/receptor.sdf",
  });
  const nativeLigandPicker = createPathOrFileInput(".sdf,.pdb,.pdbqt,.mol2,.mol", {
    pathPlaceholder: "/shared/path/native_ligand.sdf",
  });
  const singleLigandPicker = createPathOrFileInput(".sdf,.pdb,.pdbqt,.mol2,.mol", {
    pathPlaceholder: "/shared/path/ligand.sdf",
  });
  const ligandPaths = textarea("/shared/path/lig1.sdf\n/shared/path/lig2.sdf");
  const sourceMode = select([
    { value: "single", label: "Single ligand file" },
    { value: "list", label: "Ligand path list" },
  ]);

  const outputFormat = select(["sdf", "pdb", "mol2"]);
  const outputDirName = input("text", "docked_out");
  outputDirName.value = "docked_out";
  const numWorkers = numberInput(0);
  const maxInflightTasks = numberInput(0);
  const gridDimension = numberInput("");

  const singleSourceRow = row([
    field("Single ligand", singleLigandPicker.wrap, {
      required: true,
      tip: "Single ligand file. Multi-structure SDF is also supported.",
    }),
  ]);
  const listSourceRow = row([
    field("Ligand paths (one per line)", ligandPaths, {
      required: true,
      tip: "Provide one absolute/accessible ligand path per line.",
    }),
  ]);
  const setSourceMode = () => {
    const mode = sourceMode.value;
    singleSourceRow.style.display = mode === "single" ? "grid" : "none";
    listSourceRow.style.display = mode === "list" ? "grid" : "none";
  };
  sourceMode.onchange = setSourceMode;

  const inputStep = stepSection(1, "Inputs", "Select receptor/native ligand and ligand source.");
  const receptorBlock = collapsible("Receptor", true);
  receptorBlock.body.appendChild(
    row([
      field("Receptor structure", receptorPicker.wrap, {
        required: true,
        tip: "Protein/receptor structure (SDF preferred).",
      }),
      field("Native/reference ligand", nativeLigandPicker.wrap, {
        required: true,
        tip: "Native ligand used by iDockYa for defining the docking pocket.",
      }),
    ])
  );
  const ligandsBlock = collapsible("Ligands", true);
  ligandsBlock.body.appendChild(
    row([field("Ligand source mode", sourceMode, { required: true, tip: "Choose one source mode." })])
  );
  ligandsBlock.body.appendChild(singleSourceRow);
  ligandsBlock.body.appendChild(listSourceRow);
  inputStep.body.appendChild(receptorBlock.details);
  inputStep.body.appendChild(ligandsBlock.details);

  const dockingStep = stepSection(2, "Docking Parameters", "Configure iDockYa execution and outputs.");
  dockingStep.body.appendChild(
    row([
      field("Output format", outputFormat),
      field("Output dir name", outputDirName),
      field("Workers (0=auto)", numWorkers, {
        tip: "Number of parallel workers. 0 auto-detects available CPUs.",
      }),
      field("Max inflight tasks (0=auto)", maxInflightTasks, {
        tip: "Upper bound for submitted-but-not-yet-written tasks.",
      }),
      field("Grid dimension (optional)", gridDimension),
    ])
  );

  const runtimeStep = backendSection();
  const actions = submitBar("Submit iDockYa Job");

  const loadBackends = async () => {
    actions.setStatus("Detecting backends...");
    try {
      const data = await fetchJson("/api/v1/ext/docking/idockya/backends");
      runtimeStep.setBackends(data.available || ["local"], data.default || "local");
      actions.setStatus("");
    } catch (err) {
      actions.setStatus(`Backend detection failed: ${err.message || err}`, "error");
    }
  };

  actions.button.onclick = async () => {
    try {
      actions.setBusy(true);
      if (!receptorPicker.hasSelection() || !nativeLigandPicker.hasSelection()) {
        throw new Error("Receptor and native ligand are required.");
      }
      const mode = sourceMode.value;
      if (mode === "single" && !singleLigandPicker.hasSelection()) {
        throw new Error("Single ligand input is required for single mode.");
      }
      if (mode === "list" && !String(ligandPaths.value || "").trim()) {
        throw new Error("Ligand path list is required for list mode.");
      }

      const formData = new FormData();
      receptorPicker.appendToFormData(formData, "receptor_file", "receptor_path");
      nativeLigandPicker.appendToFormData(formData, "native_ligand_file", "native_ligand_path");
      if (mode === "single") {
        singleLigandPicker.appendToFormData(formData, "single_ligand_file", "single_ligand_path");
      } else {
        formData.append("ligand_paths", ligandPaths.value || "");
      }

      formData.append("output_format", outputFormat.value || "sdf");
      formData.append("output_dir_name", outputDirName.value || "docked_out");
      formData.append("num_workers", String(Number(numWorkers.value || 0)));
      formData.append("max_inflight_tasks", String(Number(maxInflightTasks.value || 0)));
      formData.append("grid_dimension", gridDimension.value || "");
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
      const response = await fetch(`${basePath()}/api/v1/ext/docking/idockya/run-upload`, {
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
  loadBackends();
  return root;
};

const buildIDockYaAnalysisPanel = () => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";

  const { controls, jobSelect, refresh, analyze, status } = createAnalysisControls();

  const viewer = createDockingMolstarViewer({
    title: "3D Pose Viewer (Mol*)",
    description: "Inspect iDockYa receptor and docked ligand poses.",
  });
  viewer.panel.style.display = "none";

  const results = document.createElement("div");
  results.style.display = "grid";
  results.style.gap = "0.8rem";

  const loadJobs = async () => {
    status.style.color = "#334155";
    status.textContent = "Loading jobs...";
    try {
      const data = await fetchJson("/api/v1/ext/docking/idockya/jobs");
      const items = data.items || [];
      jobSelect.replaceChildren();
      items.forEach((job) => {
        const option = document.createElement("option");
        option.value = job.job_id;
        option.textContent = formatJobOptionLabel(job);
        jobSelect.appendChild(option);
      });
      status.textContent = items.length ? "" : "No iDockYa jobs found.";
    } catch (err) {
      status.style.color = "#b91c1c";
      status.textContent = `Failed to load jobs: ${err.message || err}`;
    }
  };

  const renderAnalysis = (payload) => {
    results.replaceChildren();
    const poseItems = (payload.pose_files || []).map((item, idx) => ({
      id: `pose-${idx}`,
      ...item,
      url: `${basePath()}${item.url}`,
      noHUrl: `${basePath()}${item.url}`,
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

    const posesCard = document.createElement("div");
    posesCard.style.border = "1px solid var(--border, #e2e8f0)";
    posesCard.style.borderRadius = "0.6rem";
    posesCard.style.padding = "0.8rem";
    posesCard.style.background = "var(--card, #ffffff)";
    const title = document.createElement("div");
    title.textContent = "Pose Files";
    title.style.fontWeight = "600";
    posesCard.appendChild(title);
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
      const payload = await fetchJson(`/api/v1/ext/docking/idockya/analysis/${jobSelect.value}`);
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

const buildIDockYaPanel = () => {
  return buildTabbedPanel({
    tabs: [
      { label: "Run", panel: buildIDockYaRunPanel() },
      { label: "Analysis", panel: buildIDockYaAnalysisPanel() },
    ],
  });
};

export { buildIDockYaPanel };
