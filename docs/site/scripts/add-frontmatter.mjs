#!/usr/bin/env node
/** Adapt Modo's plain Markdown to Starlight's directory-based routes. */
import { readdir, readFile, rename, writeFile } from 'node:fs/promises';
import { basename, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = fileURLToPath(new URL('../src/content/docs/api/', import.meta.url));

async function walk(dir) {
  for (const entry of await readdir(dir, { withFileTypes: true })) {
    const file = join(dir, entry.name);
    if (entry.isDirectory()) {
      await walk(file);
      continue;
    }
    if (!entry.name.endsWith('.md')) continue;

    const raw = await readFile(file, 'utf8');
    if (raw.startsWith('---')) continue;

    // Astro ignores files starting with an underscore. Modo uses _index.md
    // for package and module pages and links to sibling Markdown files.
    const index = entry.name === '_index.md';
    const title = index ? basename(dir) : basename(file, '.md');
    const body = raw
      .replace(/^fn def /gm, 'def ')
      .replace(/^# `[^`\n]+`\n/m, '')
      .replace(/\]\(([\w/.-]+)\.md\)/g, (_, target) => {
        const route = target.replace(/\/_index$/, '').toLowerCase();
        return `](${index ? './' : '../'}${route}/)`;
      });
    await writeFile(file, `---\ntitle: ${JSON.stringify(title)}\n---\n\n${body}`);
    if (index) await rename(file, join(dir, 'index.md'));
  }
}

await walk(root);
