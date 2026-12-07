import { el } from './shared.js';

// Tiny inline markup: **bold**, *italic* or _italic_, ~~strike~~, `code`.
// Builds DOM nodes and text nodes only (never innerHTML), so player text can't inject HTML.
// Line breaks come from the CSS (white-space: pre-wrap).
const INLINE = [
  [/`([^`\n]+)`/, 'code', false],
  [/\*\*(.+?)\*\*(?!\*)/s, 'strong', true],
  [/~~(.+?)~~/s, 's', true],
  [/\*(?=\S)(.+?)(?<=\S)\*/s, 'em', true],
  [/(?<!\w)_(?=\S)(.+?)(?<=\S)_(?!\w)/s, 'em', true],
];

export function md(text) {
  const out = document.createDocumentFragment();
  let rest = String(text);
  while (rest) {
    let best = null;
    for (const [re, tag, nest] of INLINE) {
      const m = re.exec(rest);
      if (m && (!best || m.index < best.m.index)) best = { m, tag, nest };
    }
    if (!best) { out.append(rest); break; }
    const { m, tag, nest } = best;
    if (m.index) out.append(rest.slice(0, m.index));
    out.append(el(tag, {}, nest ? md(m[1]) : m[1]));
    rest = rest.slice(m.index + m[0].length);
  }
  return out;
}
