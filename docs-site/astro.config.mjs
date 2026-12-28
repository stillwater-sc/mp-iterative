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
        './src/styles/custom.css',
      ],
      social: [
        { icon: 'github', label: 'GitHub', href: 'https://github.com/stillwater-sc/mp-iterative' },
      ],
      editLink: {
        baseUrl: 'https://github.com/stillwater-sc/mp-iterative/edit/main/docs/',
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
          label: 'Krylov Applications',
          items: [
            'applications/overview',
            'applications/heat-sink-2d',
            'applications/double-glazing-2d',
            'applications/reservoir-3d',
            'applications/elasticity-3d',
            'applications/pressure-projection-3d',
            'applications/stokes-3d',
            'applications/helmholtz-3d',
            'applications/semiconductor-3d',
            'applications/quantum-orbital-3d',
            'applications/tomography-3d',
            'applications/number-formats',
            'applications/hardware',
            'applications/cost-model',
          ],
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
