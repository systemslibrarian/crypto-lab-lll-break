import { defineConfig } from 'vite';
import pyodideAssets from 'crypto-lab-hidden-bit/vite-pyodide';
import pythonKit from 'crypto-lab-hidden-bit/vite-python-kit';

export default defineConfig({
  worker: { format: 'es' as const },
  plugins: [
    pyodideAssets(),
    pythonKit({ directory: 'python', fileName: 'lll-break-python-kit.zip', prefix: 'lll-break-python-kit' }),
  ],
  base: '/crypto-lab-lll-break/',
  build: { target: 'es2022' },
});
