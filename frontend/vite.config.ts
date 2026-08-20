import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'
import path from 'path'
import { fileURLToPath } from 'url'

const __dirname = path.dirname(fileURLToPath(import.meta.url))

export default defineConfig({
  plugins: [react()],
  resolve: {
    alias: {
      '@': path.resolve(__dirname, './src'),
    },
  },
  build: {
    minify: true,
    sourcemap: false,
  },
  server: {
    port: 3000,
    proxy: {
      '/api': {
        // Matches the Flask development default in config.py. Override locally
        // with MOLEVIA_API_PROXY when validating a separate development server.
        target: process.env.MOLEVIA_API_PROXY || 'http://localhost:5001',
        changeOrigin: true,
      },
    },
  },
})
