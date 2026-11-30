// Runs the T1 web-engine harness with the repository's own vitest:
//   cd web && npx vitest run --config ../docs/audit/T1/harness/vitest.audit.config.mjs
const here = new URL('.', import.meta.url).pathname;
export default {
  root: here,
  server: { fs: { allow: [here + '../../../..'] } },
  test: { include: ['web_harness.audit.ts'], testTimeout: 900000 },
};
