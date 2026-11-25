#!/usr/bin/env node
// Drives a running webcontrol-rs (WC=http://localhost:5077) through its HTTP and WebSocket API, for bridge.sh runs.
// Usage: wc.mjs <command> [args]: action <name> [arg] [arg1], open <dir/file>, send <gcode>, get <path>,
// put <section> <json values>, watch <seconds> (prints run status and the current line every 0.25 s).
const base = process.env.WC ?? "http://localhost:5077";
const [cmd, ...args] = process.argv.slice(2);

const get = async (path) => (await fetch(base + path)).json();
const form = async (path, fields) => {
  const body = new FormData();
  Object.entries(fields).forEach(([k, v]) => body.append(k, v));
  const res = await fetch(base + path, { method: "POST", body });
  return `${res.status} ${await res.text()}`;
};

const action = (command, arg = "", arg1 = "") =>
  new Promise((resolve, reject) => {
    const ws = new WebSocket(base.replace(/^http/, "ws") + "/ws?ns=%2FMaslowCNC");
    ws.onmessage = (event) => {
      if (JSON.parse(event.data).event !== "connect") return;
      ws.send(JSON.stringify({ ns: "/MaslowCNC", event: "action", data: { data: { command, arg, arg1 } } }));
      setTimeout(() => (ws.close(), resolve("sent")), 300);
    };
    ws.onerror = reject;
  });

const watch = async (seconds) => {
  const end = Date.now() + seconds * 1000;
  const start = Date.now();
  while (Date.now() < end) {
    const main = await get("/api/main");
    console.log(((Date.now() - start) / 1000).toFixed(2), main.status.jobInProgress, main.gcode.lineIndex, main.gcode.line);
    await new Promise((r) => setTimeout(r, 250));
  }
};

const commands = {
  action: () => action(...args),
  open: () => form("/openGCode", { selectedGCode: args[0] }),
  send: () => form("/sendGCode", { gcode: args[0] }),
  get: async () => JSON.stringify(await get(args[0])),
  put: async () => {
    const res = await fetch(`${base}/api/settings/${args[0]}`, {
      method: "PUT",
      headers: { "content-type": "application/json" },
      body: JSON.stringify({ values: JSON.parse(args[1]) }),
    });
    return `${res.status} ${(await res.text()).slice(0, 300)}`;
  },
  watch: () => watch(Number(args[0] ?? 10)),
};
const out = await commands[cmd]();
if (out !== undefined) console.log(out);
