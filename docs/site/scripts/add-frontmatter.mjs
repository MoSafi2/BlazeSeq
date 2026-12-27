#!/usr/bin/env node
/** Adapt Modo's plain Markdown to Starlight's directory-based routes. */
import { readdir, readFile, rename, writeFile } from 'node:fs/promises';
import { basename, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = fileURLToPath(new URL('../src/content/docs/api/', import.meta.url));

// Index.md and the generated module index.md share a Starlight route.
// Move the type first so the module rename is safe on case-insensitive disks.
// Starlight also strips a trailing /index from module routes.
function routePath(path) {
  return path
    .replace(/(^|\/)index(?=\/|$)/g, '$1index-module')
    .replace(/(^|\/)Index$/, '$1index-type');
}

async function walk(dir) {
  const entries = await readdir(dir, { withFileTypes: true });
  entries.sort((a, b) => Number(a.name === '_index.md') - Number(b.name === '_index.md'));
  for (const entry of entries) {
    const file = join(dir, entry.name);
    if (entry.isDirectory()) {
      await walk(file);
      if (entry.name === 'index') await rename(file, join(dir, routePath(entry.name)));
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
        const route = routePath(target).replace(/\/_index$/, '').toLowerCase();
        return `](${index ? './' : '../'}${route}/)`;
      });
    await writeFile(file, `---\ntitle: ${JSON.stringify(title)}\n---\n\n${body}`);
    const dest = index ? 'index' : routePath(title);
    if (dest + '.md' !== entry.name) await rename(file, join(dir, dest + '.md'));
  }
}

await walk(root);
