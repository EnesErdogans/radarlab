// Loader + checker for golden/frames.json (M2). The checker is written against the file layout once it lands.
import { existsSync, readFileSync } from 'node:fs';
import { resolve } from 'node:path';

export function loadGolden(name: string): any | null {
  const p = resolve(__dirname, '../../golden', name);
  return existsSync(p) ? JSON.parse(readFileSync(p, 'utf8')) : null;
}

export function checkFramesGolden(g: any): void {
  throw new Error(`frames.json checker not written yet (keys: ${Object.keys(g).join(', ')})`);
}
