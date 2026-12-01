// Optional shared/ inputs (docs/design/3d.md §6.3) loaded at build time. Files that do not exist yet
// simply resolve to null, so the web build stays green while the Python agent adds them.
const files = import.meta.glob('../../shared/*.json', { eager: true, import: 'default' }) as Record<string, unknown>;

export function sharedJson<T = unknown>(name: string): T | null {
  const v = files[`../../shared/${name}`];
  return (v as T) ?? null;
}
