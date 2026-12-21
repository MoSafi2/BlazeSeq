import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import examples from './scripts/examples.mjs';

const base = (process.env.DOCS_BASE || '/BlazeSeq').replace(/\/$/, '');
const quickStart = base + '/overview/#quick-start';
const formats = ['FASTQ', 'FASTA', 'FAI', 'BED', 'GFF3', 'GTF'];
const link = (label, path) => ({ label, link: '/' + path + '/' });

export default defineConfig({
  site: 'https://mosafi2.github.io',
  base,
  redirects: {
    '/try': quickStart,
    '/install': quickStart,
    '/ownership': base + '/reading/',
    '/writing': base + '/reading/#write-filtered-fastq',
    '/filter': base + '/reading/#write-filtered-fastq',
    '/troubleshooting': base + '/reading/#propagate-errors',
    '/performance': base + '/reading/#gzip-input',
    ...Object.fromEntries(formats.map(name => {
      const slug = name.toLowerCase();
      return ['/formats/' + slug, base + '/formats/#' + slug];
    })),
  },
  markdown: { remarkPlugins: [examples] },
  integrations: [starlight({
    title: 'BlazeSeq',
    description: 'High-performance bioinformatics I/O for Mojo',
    customCss: ['./src/handbook.css'],
    components: { Header: './src/Header.astro' },
    sidebar: [
      link('Getting started', 'overview'),
      link('Reading and writing', 'reading'),
      link('File formats', 'formats'),
      link('Batches and GPU', 'device-batches'),
      link('Mojo API reference', 'api'),
    ],
    social: [{ icon: 'github', label: 'GitHub', href: 'https://github.com/MoSafi2/BlazeSeq' }],
  })],
  output: 'static',
});
