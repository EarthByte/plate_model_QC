// Word version of the plate-model assessment report.
//
// Reads report_blocks.json and the figures/ folder written by
// notes/reports/build_assessment_report.py and writes report.docx beside them.
//
// Usage:  node build_docx.js <report folder> [output.docx] [<blocks file in the folder>]
// Block types: h1, byline, h2, h3, kp (a key point), p, ref, fig, table.
// Needs the npm package "docx".
const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, ImageRun, Table, TableRow, TableCell, Footer, PageNumber,
  AlignmentType, HeadingLevel, WidthType, BorderStyle, ShadingType, VerticalAlign,
} = require("docx");

const folder = process.argv[2];
const target = process.argv[3] || path.join(folder, "report.docx");
const blocks = JSON.parse(fs.readFileSync(path.join(folder, process.argv[4] || "report_blocks.json"), "utf8"));   // a third argument names another blocks file

const FONT = "Times New Roman";
const PAGE_W = 11906, PAGE_H = 16838, MARGIN = 1417;          // A4, 2.5 cm margins (DXA)
const TEXT_W = PAGE_W - 2 * MARGIN;                           // 9072 DXA = 16 cm
const IMG_W = 604, IMG_H_MAX = 830;                           // pixels at 96 per inch: 16 cm wide, at most 22 cm high

// model keys as they appear in tables -> readable names that can wrap
const NAMES = {
  Cao2024: "Cao 2024", Muller2025: "Müller 2025", Muller2022: "Müller 2022", Merdith2021: "Merdith 2021",
  Domeier2014: "Domeier 2014", ScoteseWright2018: "Scotese & Wright 2018", Scotese2016: "Scotese 2016",
  TorsvikCocks2017: "Torsvik & Cocks 2017", Li2008: "Li 2008", Wu2024: "Wu 2024",
  Zahirovic2022: "Zahirovic 2022", Corcho2026: "Corcho 2026", Tomopac2: "Tomopac2", Li2023: "Li 2023",
};
const nice = (s) => (Object.prototype.hasOwnProperty.call(NAMES, s) ? NAMES[s] : s);

function pngSize(file) {
  const b = fs.readFileSync(file);
  return { w: b.readUInt32BE(16), h: b.readUInt32BE(20), data: b };
}

const run = (text, opt = {}) => new TextRun({ text, font: FONT, size: 22, ...opt });

function body(text) {
  return new Paragraph({ children: [run(text)], spacing: { after: 160, line: 300 }, alignment: AlignmentType.LEFT });
}

function caption(label, text, keepNext) {
  return new Paragraph({
    children: [run(label + " ", { bold: true, size: 20 }), run(text, { size: 20 })],
    spacing: { before: keepNext ? 200 : 80, after: keepNext ? 80 : 280, line: 260 }, keepNext,
  });
}

function figure(b) {
  const img = pngSize(path.join(folder, b.file));
  let w = IMG_W, h = Math.round((IMG_W * img.h) / img.w);
  if (h > IMG_H_MAX) { h = IMG_H_MAX; w = Math.round((IMG_H_MAX * img.w) / img.h); }
  return [
    new Paragraph({
      children: [new ImageRun({ type: "png", data: img.data, transformation: { width: w, height: h },
        altText: { title: `Figure ${b.number}`, description: b.caption, name: `Figure ${b.number}` } })],
      alignment: AlignmentType.CENTER, spacing: { before: 200, after: 0 }, keepNext: true,
    }),
    caption(`Figure ${b.number}.`, b.caption, false),
  ];
}

function widths(b) {
  const n = b.columns.length;
  let w;
  if (b.key === "models") w = [1900, 1500, 1200, 1100, 1000];
  else if (b.key === "rec") w = [1750, 1050];
  else w = [2300, 800];                                        // criterion, weight, then one column per model
  if (b.key === "models" || b.key === "rec") {
    w.push(TEXT_W - w.reduce((a, c) => a + c, 0));
  } else {
    const rest = n - 2, each = Math.floor((TEXT_W - 3100) / rest);
    for (let k = 0; k < rest; k++) w.push(each);
    w[w.length - 1] += TEXT_W - w.reduce((a, c) => a + c, 0);
  }
  return w;
}

function table(b) {
  const w = widths(b);
  const size = b.columns.length > 6 ? 16 : 18;
  // which columns are centred: the numeric ones
  const centred = b.key === "models" ? [0, 0, 1, 1, 1, 0] : b.key === "rec" ? [0, 1, 0] : b.columns.map((c, k) => k > 0);
  const line = { style: BorderStyle.SINGLE, size: 6, color: "000000" };
  const thin = { style: BorderStyle.SINGLE, size: 2, color: "999999" };
  const none = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
  const cell = (text, k, opt = {}) => new TableCell({
    width: { size: w[k], type: WidthType.DXA },
    margins: { top: 50, bottom: 50, left: 70, right: 70 },
    verticalAlign: VerticalAlign.TOP,
    shading: opt.head ? { type: ShadingType.CLEAR, fill: "EDEDED", color: "auto" } : undefined,
    borders: { top: opt.head ? line : opt.first ? line : thin, bottom: opt.last || opt.head ? line : thin, left: none, right: none },
    children: [new Paragraph({
      children: [run(text, { size, bold: !!opt.head || !!opt.bold })],
      alignment: centred[k] ? AlignmentType.CENTER : AlignmentType.LEFT,
      spacing: { after: 0, line: 240 },
    })],
  });
  const rows = [new TableRow({ tableHeader: true, cantSplit: true, children: b.columns.map((c, k) => cell(nice(c), k, { head: true })) })];
  b.rows.forEach((r, i) => {
    const total = r[0] === "Quality factor Q";
    rows.push(new TableRow({ cantSplit: true, children: r.map((v, k) => cell(nice(v), k, { last: i === b.rows.length - 1, bold: total })) }));
  });
  const out = [];
  if (b.caption) out.push(caption(`Table ${b.number}.`, b.caption, true));
  out.push(new Table({ width: { size: TEXT_W, type: WidthType.DXA }, columnWidths: w, rows }));
  out.push(new Paragraph({ children: [], spacing: { after: 200 } }));
  return out;
}

const children = [];
let title = "Report";
for (let i = 0; i < blocks.length; i++) {
  const b = blocks[i];
  if (b.type === "h1") {
    title = b.text;
    children.push(new Paragraph({ heading: HeadingLevel.TITLE, children: [new TextRun({ text: b.text })] }));
  } else if (b.type === "byline") {
    // affiliation marks written as superscript digits (Liu¹,², Müller²) become superscript runs, the comma between
    // two marks included, so that the Word file sets them as a typesetter would
    const SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    const parts = b.text.split(/([⁰¹²³⁴⁵⁶⁷⁸⁹]+(?:,[⁰¹²³⁴⁵⁶⁷⁸⁹]+)*)/).filter((s) => s);
    const runs = parts.map((s) => SUP.includes(s[0])
      ? run(s.replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]/g, (c) => String(SUP.indexOf(c))), { italics: true, size: 20, superScript: true })
      : run(s, { italics: true, size: 20 }));
    children.push(new Paragraph({ children: runs, spacing: { after: 320 } }));
  } else if (b.type === "h2") {
    children.push(new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun({ text: b.text })] }));
  } else if (b.type === "h3") {
    children.push(new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun({ text: b.text })] }));
  } else if (b.type === "kp") {
    children.push(new Paragraph({ children: [run(b.text)], spacing: { after: 100, line: 300 }, indent: { left: 360 } }));
  } else if (b.type === "p") {
    // the caption of a table is written with the table itself
    const next = blocks[i + 1];
    if (next && next.type === "table" && next.caption && b.text === `Table ${next.number}. ${next.caption}`) continue;
    children.push(body(b.text));
  } else if (b.type === "ref") {
    const hanging = /^[^ ]+, .*\(\d{4}\)/.test(b.text);
    children.push(new Paragraph({
      children: [run(b.text, { size: 20 })], spacing: { after: 100, line: 260 },
      indent: hanging ? { left: 360, hanging: 360 } : undefined,
    }));
  } else if (b.type === "fig") {
    children.push(...figure(b));
  } else if (b.type === "table") {
    children.push(...table(b));
  }
}

const doc = new Document({
  title, creator: "plateqc", description: "Quality assessment of global plate models",
  styles: {
    default: {
      document: { run: { font: FONT, size: 22 } },
      title: { run: { font: FONT, size: 34, bold: true }, paragraph: { spacing: { before: 0, after: 160 }, keepNext: true } },
      heading1: { run: { font: FONT, size: 26, bold: true, color: "000000" }, paragraph: { spacing: { before: 360, after: 140 }, keepNext: true } },
      heading2: { run: { font: FONT, size: 23, bold: true, italics: true, color: "000000" }, paragraph: { spacing: { before: 240, after: 100 }, keepNext: true } },
    },
  },
  sections: [{
    properties: { page: { size: { width: PAGE_W, height: PAGE_H }, margin: { top: MARGIN, bottom: MARGIN, left: MARGIN, right: MARGIN } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER,
      children: [new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 18 })] })] }) },
    children,
  }],
});

Packer.toBuffer(doc).then((buf) => { fs.writeFileSync(target, buf); console.log("written", target, buf.length, "bytes"); });
