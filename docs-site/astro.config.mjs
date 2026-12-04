import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';

export default defineConfig({
  site: 'https://stillwater-sc.github.io',
  base: '/mp-iterative',
  markdown: {
    remarkPlugins: [remarkMath],
    rehypePlugins: [rehypeKatex],
  },
  integrations: [
    starlight({
      title: 'Mixed-Precision Iterative Solvers',
      description: 'Stationary and Krylov iterative solvers under custom arithmetic, composing MTL5 and Universal',
      customCss: [
        'katex/dist/katex.min.css',
      ],
      social: [
        { icon: 'github', label: 'GitHub', href: 'https://github.com/stillwater-sc/mp-iterative' },
      ],
      editLink: {
        baseUrl: 'https://github.com/stillwater-sc/mp-iterative/edit/main/docs-site/',
      },
      sidebar: [
        {
          label: 'Getting Started',
          autogenerate: { directory: 'getting-started' },
        },
        {
          label: 'Stationary Methods',
          autogenerate: { directory: 'stationary' },
        },
        {
          label: 'Roadmap',
          autogenerate: { directory: 'roadmap' },
        },
        {
          label: 'Related',
          items: [
            { label: 'MTL5', link: 'https://stillwater-sc.github.io/mtl5/' },
            { label: 'Universal', link: 'https://stillwater-sc.github.io/universal/' },
            { label: 'Mixed-Precision Numerics', link: 'https://stillwater-sc.github.io/mp-numerics/' },
          ],
        },
      ],
    }),
  ],
});
