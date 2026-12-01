import { defineConfig } from 'vite';

// For GitHub Pages the site lives under /<repo>/. Relative base works for any repo name.
export default defineConfig({
  base: './',
  worker: { format: 'es' },
  // shared/ (materials, presets, …) and golden/ live one level up (docs/design/3d.md §6.3)
  server: { fs: { allow: ['..'] } },
  test: { include: ['tests/**/*.test.ts'], testTimeout: 60000 },
} as any);
