import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';

export default defineConfig({
  site: 'https://mosafi2.github.io/BlazeSeq',
  base: '/BlazeSeq',
  integrations: [
    starlight({
      title: 'BlazeSeq',
      description:
        'High-performance bioinformatics I/O for Mojo with zero-copy parsing and GPU-ready data flows.',
      sidebar: [
        {
          label: 'Introduction',
          items: [
            { label: 'Overview', link: '/' },
            { label: 'Quick Start', link: '/#quick-start' },
          ],
        },
        {
          label: 'User Guide',
          items: [
            { label: 'Read FASTQ', link: '/reading/' },
            { label: 'Read SAM and BAM', link: '/alignments/' },
            { label: 'Write records', link: '/writing/' },
            { label: 'Stage FASTQ for a GPU', link: '/device-batches/' },
          ],
        },
        { label: 'API Reference', autogenerate: { directory: 'api' } },
      ],
      social: [
        { icon: 'github', label: 'GitHub', href: 'https://github.com/MoSafi2/BlazeSeq' },
      ],
    }),
  ],
  output: 'static',
});
