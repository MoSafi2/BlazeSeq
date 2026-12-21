import { readFileSync } from 'node:fs';

// Use fenced placeholders so the Markdown source also names the runnable file.
export default function examples() {
  return tree => {
    function visit(node) {
      if (node.type === 'code' && node.lang === 'example') {
        const [file, section] = node.value.trim().split('#');
        if (!/^[\w-]+\.(mojo|py)$/.test(file)) throw Error('Invalid example: ' + file);
        node.lang = file.endsWith('.py') ? 'python' : 'mojo';
        node.meta = 'title="' + file + '"';
        node.value = readFileSync(new URL('../../../examples/' + file, import.meta.url), 'utf8').trimEnd();
        if (section) {
          const part = node.value.split('\n\n').find(block => block.includes('var ' + section + ' ='));
          if (!part) throw Error('Missing example section ' + section);
          node.value = part.replace(/^def main.*\n/, '').replace(/^    /gm, '');
        }
      }
      if (node.type === 'code' && node.lang === 'bash') {
        node.value = node.value.replaceAll('DOCS_REVISION', process.env.DOCS_REV || 'main');
      }
      node.children?.forEach(visit);
    }
    visit(tree);
  };
}
