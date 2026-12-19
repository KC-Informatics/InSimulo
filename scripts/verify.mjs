import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { resolve, dirname, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import assert from 'node:assert/strict';

export const root = fileURLToPath(new URL('../', import.meta.url));
export const hash = data => createHash('sha256').update(data).digest('hex');
export function check(base) {
  const entries = readFileSync(resolve(base,'SHA256SUMS.txt'),'utf8').trimEnd().split(/\r?\n/);
  assert(entries.length);
  for(const line of entries) {
    const match = /^([0-9a-f]{64})  (.+)$/.exec(line);
    assert(match,'Malformed checksum');
    const file = resolve(base,match[2]);
    assert(file.startsWith(resolve(base)+sep));
    assert.equal(hash(readFileSync(file)),match[1],match[2]);
  }
  console.log('Verified '+entries.length+' files in '+resolve(base));
}
check(root);
check(resolve(root,'Offline'));
