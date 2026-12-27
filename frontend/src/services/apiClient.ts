import axios from 'axios';

const API_BASE_URL = (import.meta as any).env?.VITE_API_BASE_URL || '/api/v1';
let csrfToken = '';
let bootstrap: Promise<string> | null = null;

async function getCsrfToken(): Promise<string> {
  if (csrfToken) return csrfToken;
  if (!bootstrap) {
    bootstrap = axios.get(API_BASE_URL + '/auth/session', { timeout: 30000 })
      .then(response => {
        csrfToken = response.data.csrf_token;
        return csrfToken;
      }).finally(() => { bootstrap = null; });
  }
  return bootstrap;
}


export const apiClient = axios.create({
  baseURL: API_BASE_URL,
  headers: {
    'Content-Type': 'application/json',
  },
  timeout: 30000,
});

apiClient.interceptors.request.use(async config => {
  if (!['get', 'head', 'options'].includes((config.method || 'get').toLowerCase())) {
    config.headers.set('X-CSRF-Token', await getCsrfToken());
  }
  return config;
});

apiClient.interceptors.response.use(
  (response) => {
    if (response.data?.csrf_token) csrfToken = response.data.csrf_token;
    return response.data;
  },
  (error) => {
    if (error.response?.status === 401 && !error.config?.url?.includes('/auth/login')) {
      csrfToken = '';
      window.dispatchEvent(new Event('molevia:session-expired'));
    }
    if (error.response?.status === 403) csrfToken = '';
    const message = error.response?.data?.message || error.response?.data?.error || error.message || 'An error occurred';
    return Promise.reject(new Error(message));
  }
);

export default apiClient;
