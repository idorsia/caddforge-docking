export const basePath = () => window.__BASE_PATH__ || "";

export const fetchJson = async (path, options = {}) => {
  const res = await fetch(`${basePath()}${path}`, {
    credentials: "same-origin",
    ...options,
  });
  const data = await res.json().catch(() => ({}));
  if (!res.ok) {
    const detail = data?.detail || `Request failed (${res.status})`;
    throw new Error(typeof detail === "string" ? detail : JSON.stringify(detail));
  }
  return data;
};

export const styleTabButton = (btn) => {
  btn.style.border = "1px solid var(--tab-border, #e2e8f0)";
  btn.style.borderRadius = "0.2rem 0.2rem 0 0";
  btn.style.padding = "0.5rem 1rem";
  btn.style.cursor = "pointer";
  btn.style.background = "transparent";
  btn.style.color = "var(--tab-ink, #0f172a)";
};

export const buildTabbedPanel = ({ tabs = [] } = {}) => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";

  const tabsBar = document.createElement("div");
  tabsBar.style.display = "flex";
  tabsBar.style.gap = "0.6rem";
  tabsBar.style.flexWrap = "wrap";
  tabsBar.style.borderBottom = "1px solid var(--tab-border, #e2e8f0)";
  tabsBar.style.paddingBottom = "0.5rem";

  const content = document.createElement("div");
  const normalized = tabs.map((tab) => ({
    ...tab,
    button: document.createElement("button"),
  }));
  normalized.forEach((tab) => {
    tab.button.textContent = tab.label;
    styleTabButton(tab.button);
  });

  const setActive = (selected) => {
    normalized.forEach((tab) => {
      const btn = tab.button;
      btn.style.borderColor = "var(--tab-border, #e2e8f0)";
      btn.style.color = "var(--tab-ink, #0f172a)";
      btn.style.borderBottom = "2px solid transparent";
    });
    selected.button.style.borderColor = "var(--tab-active-border, #0ea5a4)";
    selected.button.style.color = "var(--tab-active-ink, #0f766e)";
    selected.button.style.borderBottom = "2px solid var(--tab-active-border, #0ea5a4)";
    content.replaceChildren(selected.panel);
  };

  normalized.forEach((tab) => {
    tab.button.onclick = () => setActive(tab);
    tabsBar.appendChild(tab.button);
  });
  if (normalized.length) setActive(normalized[0]);

  container.appendChild(tabsBar);
  container.appendChild(content);
  return container;
};

export const createAnalysisControls = () => {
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
  return { controls, jobSelect, refresh, analyze, status };
};

export const buildScoreTableCard = ({ rows = [], onRowClick = null } = {}) => {
  const scoreWrap = document.createElement("div");
  scoreWrap.style.marginTop = "0.8rem";
  scoreWrap.style.border = "1px solid var(--border, #e2e8f0)";
  scoreWrap.style.borderRadius = "0.6rem";
  scoreWrap.style.padding = "0.7rem";
  scoreWrap.style.display = "grid";
  scoreWrap.style.gap = "0.6rem";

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
        if (onRowClick) {
          tr.style.cursor = "pointer";
          tr.title = "Click to load this pose in the viewer";
          tr.onclick = () => onRowClick(entry);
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
  return scoreWrap;
};
