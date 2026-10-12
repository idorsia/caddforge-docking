import { buildTabbedPanel } from "./common.js";

let cachedPanels = null;

const loadPanels = async () => {
  if (cachedPanels) return cachedPanels;
  const url = new URL(import.meta.url);
  const cb = url.searchParams.get("cb");
  const qs = cb ? `?cb=${encodeURIComponent(cb)}` : "";
  const loadOne = async (spec) => {
    try {
      return await import(spec);
    } catch (err) {
      const message = err?.message || String(err);
      throw new Error(`Failed to import ${spec}: ${message}`);
    }
  };
  const [unidock, idockya, gnina] = await Promise.all([
    loadOne(`./unidock_panel.js${qs}`),
    loadOne(`./idockya_panel.js${qs}`),
    loadOne(`./gnina_panel.js${qs}`),
  ]);
  cachedPanels = {
    buildUniDockPanel: unidock.buildUniDockPanel,
    buildIDockYaPanel: idockya.buildIDockYaPanel,
    buildGninaPanel: gnina.buildGninaPanel,
  };
  return cachedPanels;
};

export default async function DockingPage() {
  const { buildUniDockPanel, buildIDockYaPanel, buildGninaPanel } = await loadPanels();
  return buildTabbedPanel({
    tabs: [
      { label: "UniDock", panel: buildUniDockPanel() },
      { label: "iDockYa", panel: buildIDockYaPanel() },
      { label: "gnina", panel: buildGninaPanel() },
    ],
  });
}
