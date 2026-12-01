// The default material library, loaded from the shared single source of truth (3d.md §6.3).
import materialsJson from '../../../shared/materials.json';
import { MaterialLibrary, type MaterialsFile } from './materials';

export const MATERIALS = new MaterialLibrary(materialsJson as unknown as MaterialsFile);
