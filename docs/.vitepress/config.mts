import { existsSync, readFileSync } from 'node:fs'
import { resolve } from 'node:path'
import { withMermaid } from 'vitepress-plugin-mermaid'

// formal's sidebar of the API pages (docs/api/_sidebar.json), when the API has been generated
const apiSidebarFile = resolve(__dirname, '../api/_sidebar.json')
const apiSidebar = existsSync(apiSidebarFile) ? JSON.parse(readFileSync(apiSidebarFile, 'utf-8')) : []

const config = withMermaid({
  title: 'GIDEON',
  description: 'Generated Interpolations and Derivatives, Exact to Order N: finite-difference and finite-volume stencil operators for HPC',
  base: '/GIDEON/',
  srcExclude: ['ford.md', 'brand/**', '**/_tables/**', 'guide/_operators-table.md', 'examples/**'],
  // VitePress 1.6 prefetches the page of every link in view through link.pathname, which the SVG links of the API's
  // Mermaid diagrams lack (a TypeError in production; fixed in VitePress 2, vuejs/vitepress#5442)
  router: { prefetchLinks: false },

  head: [
    ['link', { rel: 'icon', type: 'image/svg+xml', href: '/GIDEON/favicon.svg', media: '(prefers-color-scheme: light)' }],
    ['link', { rel: 'icon', type: 'image/svg+xml', href: '/GIDEON/favicon-dark.svg', media: '(prefers-color-scheme: dark)' }],
    ['link', { rel: 'icon', type: 'image/png', sizes: '32x32', href: '/GIDEON/favicon-32.png' }],
    ['link', { rel: 'icon', type: 'image/png', sizes: '16x16', href: '/GIDEON/favicon-16.png' }],
    ['link', { rel: 'apple-touch-icon', sizes: '180x180', href: '/GIDEON/apple-touch-icon.png' }],
    ['meta', { name: 'theme-color', content: '#f3ede1', media: '(prefers-color-scheme: light)' }],
    ['meta', { name: 'theme-color', content: '#11100c', media: '(prefers-color-scheme: dark)' }],
    // the theme-aware videos of the pages: <video class="light-only"> / <video class="dark-only">
    ['style', {}, '.dark-only{display:none}.dark .dark-only{display:block}.dark .light-only{display:none}'],
  ],
  // the Open Graph card: the preview social sites and chats show for a link to these pages; the image,
  // docs/public/og.png, is made by scripts/og_card.py (and is also the GitHub social preview)
  transformHead({ pageData, siteData }) {
    const site = `https://szaghi.github.io${siteData.base}`
    const page = pageData.relativePath.replace(/(^|\/)index\.md$/, '$1').replace(/\.md$/, '.html')
    const title = pageData.title && pageData.title !== siteData.title ? `${pageData.title} | ${siteData.title}` : siteData.title
    return [
      ['meta', { property: 'og:type', content: 'website' }],
      ['meta', { property: 'og:site_name', content: siteData.title }],
      ['meta', { property: 'og:title', content: title }],
      ['meta', { property: 'og:description', content: pageData.description || siteData.description }],
      ['meta', { property: 'og:url', content: site + page }],
      ['meta', { property: 'og:image', content: `${site}og.png` }],
      ['meta', { property: 'og:image:width', content: '1280' }],
      ['meta', { property: 'og:image:height', content: '640' }],
      ['meta', { property: 'og:image:alt', content: `${siteData.title}: ${siteData.description}` }],
      ['meta', { name: 'twitter:card', content: 'summary_large_image' }],
    ]
  },

  markdown: {
    math: true,
    languages: ['fortran-free-form', 'fortran-fixed-form'],
    languageAlias: {
      fortran: 'fortran-free-form',
      f90: 'fortran-free-form',
      f03: 'fortran-free-form',
      f08: 'fortran-free-form',
    },
  },

  themeConfig: {
    logo: { light: '/logo-nav.svg', dark: '/logo-nav-dark.svg', alt: 'GIDEON' },
    siteTitle: 'GIDEON',
    nav: [
      { text: 'Start',     link: '/guide/' },
      { text: 'Tutorials', link: '/tutorials/' },
      { text: 'Cookbook',  link: '/cookbook/' },
      { text: 'V&V',       link: '/verification/' },
      { text: 'API',       link: '/api/' },
      { text: 'GitHub',    link: 'https://github.com/szaghi/GIDEON' },
    ],

    // One sidebar for the whole site, in reading order: it is also the chain of the Previous / Next links at the foot
    // of every page, so reading straight through goes start -> tutorials -> recipes -> reference -> verification.
    // A collapsed group opens by itself on its own pages. scripts/check_docs.py fails when a page is missing here.
    sidebar: {
      // the module pages written by formal (docs:build runs it first), with its own sidebar
      '/api/': [
        { text: 'Back to the documentation', link: '/guide/' },
        { text: 'API', items: [{ text: 'Overview', link: '/api/' }] },
        ...apiSidebar,
      ],
      '/': [
        { text: 'Start here', items: [
          { text: 'About',        link: '/guide/' },
          { text: 'Installation', link: '/guide/installation' },
          { text: 'Quick Start',  link: '/guide/quickstart' },
          { text: 'Conventions',  link: '/guide/conventions' },
        ] },
        { text: 'Tutorials', collapsed: false, items: [
          { text: 'All tutorials',                       link: '/tutorials/' },
          { text: 'T1 A derivative on a periodic grid',  link: '/tutorials/fd-derivative' },
          { text: 'T2 Finite volumes, conservatively',   link: '/tutorials/fv-flux-difference' },
          { text: 'T3 Upwind faces and their mirror',    link: '/tutorials/upwind' },
          { text: 'T4 The order at run time',            link: '/tutorials/run-time-order' },
          { text: 'T5 Gradient, divergence, curl',       link: '/tutorials/operators-3d' },
          { text: 'T6 On the GPU',                       link: '/tutorials/gpu' },
          { text: 'T7 A compact derivative',             link: '/tutorials/compact-derivative' },
        ] },
        { text: 'Cookbook', collapsed: false, items: [
          { text: 'All recipes',                      link: '/cookbook/' },
          { text: 'Choose an operator and its order', link: '/cookbook/choose' },
          { text: 'Ghost cells for a window',         link: '/cookbook/ghosts' },
          { text: 'Averages and point values',        link: '/cookbook/deconvolution' },
          { text: 'Face values from point values',    link: '/cookbook/face-from-points' },
          { text: 'Dissipation dialled by a sensor',  link: '/cookbook/dissipation' },
          { text: 'Filtering a central scheme',       link: '/cookbook/filters' },
          { text: 'Compact-WENO rows',                link: '/cookbook/compact-weno' },
          { text: 'A run-time order, fast',           link: '/cookbook/run-time-order' },
          { text: 'Single and quadruple precision',   link: '/cookbook/precision' },
          { text: 'Replace ADAM\'s FDV calls',        link: '/cookbook/from-adam' },
          { text: 'Add an operator',                  link: '/cookbook/new-operator' },
        ] },
        { text: 'Reference', collapsed: false, items: [
          { text: 'Operators',     link: '/guide/operators' },
          { text: 'Compact operators', link: '/guide/compact' },
          { text: 'API',           link: '/api/' },
          { text: 'Precision',     link: '/guide/precision' },
          { text: 'The generator', link: '/guide/generator' },
          { text: 'Performance',   link: '/guide/performance' },
        ] },
        { text: 'V&V: Executive Ledger', collapsed: false, items: [
          { text: 'Executive Ledger & Orders', link: '/verification/' },
          { text: 'Methodology & V&V Scope',   link: '/verification/methodology' },
        ] },
        { text: 'V&V: AMOS Oracles', collapsed: true, items: [
          { text: 'AMOS Suite Overview',                      link: '/verification/amos' },
          { text: 'AM1 3-D Vector Calculus & Deconvolution',  link: '/verification/amos-3d' },
          { text: 'AM2 3-D Maxwell, Dissipation & Shocks',    link: '/verification/amos-maxwell' },
        ] },
        { text: 'V&V: Internal Suite', collapsed: true, items: [
          { text: 'A1 1-D Orders & Round-off Floors',   link: '/verification/orders' },
          { text: 'A2 3-D Polynomial Exactness',        link: '/verification/operators-3d' },
          { text: 'A3 Spectral & Wave-Packet Advection', link: '/verification/spectral' },
          { text: 'A4 Compact Operators',               link: '/verification/lines' },
          { text: 'A5 Compact-WENO Step Coupling',      link: '/verification/coupling' },
        ] },
        { text: 'V&V: Contracts & Regression', collapsed: true, items: [
          { text: 'Contracts & Regression Overview',    link: '/regression/' },
          { text: 'C1 Rational Rows (100-digit)',       link: '/verification/rows' },
          { text: 'C2 Exactness & Leading Error',       link: '/verification/exactness' },
          { text: 'C3 Mirrors & Symmetries',            link: '/verification/properties' },
          { text: 'C4 Run-Time Dispatch & NaN Guard',   link: '/verification/dispatch' },
          { text: 'C5 Frozen-Reference Equivalence',    link: '/verification/adam' },
          { text: 'C6 Host vs GPU Parity',              link: '/verification/device' },
          { text: 'C7 Upwind–Central Split',            link: '/verification/split' },
          { text: 'C8 Tridiagonal & Pentadiagonal',     link: '/verification/solvers' },
          { text: 'R1 Golden Baselines',                link: '/regression/golden' },
          { text: 'R2 Mutation Testing',                link: '/regression/mutation' },
          { text: 'R3 Continuous Integration',          link: '/regression/ci' },
        ] },
        { text: 'Project', collapsed: true, items: [
          { text: 'Sources',      link: '/guide/sources' },
          { text: 'Contributing', link: '/guide/contributing' },
          { text: 'Changelog',    link: '/guide/changelog' },
        ] },
      ],
    },

    socialLinks: [
      { icon: 'github', link: 'https://github.com/szaghi/GIDEON' },
    ],

    search: {
      provider: 'local',
    },

    footer: {
      message: 'Released under your choice of GPL-3.0-or-later, BSD-2-Clause, BSD-3-Clause or MIT.',
      copyright: 'Copyright © 2026 Stefano Zaghi',
    },
  },

  mermaid: {},

  vite: {
    // es2022: esbuild >=0.28 and mermaid 11.16+ reject vite 5's default es2020/safari14 target in both build and dev pre-bundling
    esbuild: {
      target: 'es2022',
    },
    optimizeDeps: {
      include: ['mermaid', 'fastdom', 'cytoscape-fcose'],
      esbuildOptions: {
        target: 'es2022',
      },
    },
    build: {
      target: 'es2022',
    },
  },
})

// vitepress-plugin-mermaid 2.0.17 injects 'debug' into optimizeDeps.include, dropped by mermaid 11.16+
if (config.vite?.optimizeDeps?.include) {
  config.vite.optimizeDeps.include = config.vite.optimizeDeps.include.filter((d) => d !== 'debug')
}

export default config
