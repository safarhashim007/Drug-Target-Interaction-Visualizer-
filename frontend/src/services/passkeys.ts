import apiClient from '@/services/apiClient';

export interface PasskeySlot {
  slot: number;
  occupied: boolean;
  person_name: string;
  user_name?: string;
  credential_id?: string;
  created_at?: string;
  last_used_at?: string | null;
}

export interface PasskeySlotsResponse {
  slots: PasskeySlot[];
  total_enrolled: number;
  max_capacity: number;
  step_up_required: boolean;
  step_up_authorized: boolean;
}

const base64UrlToBuffer = (value: string): ArrayBuffer => {
  const base64 = value.replace(/-/g, '+').replace(/_/g, '/');
  const padded = base64.padEnd(Math.ceil(base64.length / 4) * 4, '=');
  const binary = window.atob(padded);
  return Uint8Array.from(binary, (character) => character.charCodeAt(0)).buffer;
};

const bufferToBase64Url = (value: ArrayBuffer): string => {
  const bytes = new Uint8Array(value);
  let binary = '';
  bytes.forEach((byte) => (binary += String.fromCharCode(byte)));
  return window.btoa(binary).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
};

const serialiseCredential = (credential: PublicKeyCredential) => {
  const response = credential.response;
  const common = {
    id: credential.id,
    rawId: bufferToBase64Url(credential.rawId),
    type: credential.type,
    clientExtensionResults: credential.getClientExtensionResults(),
  };

  if (response instanceof AuthenticatorAttestationResponse) {
    return {
      ...common,
      response: {
        clientDataJSON: bufferToBase64Url(response.clientDataJSON),
        attestationObject: bufferToBase64Url(response.attestationObject),
        transports: response.getTransports?.() ?? [],
      },
    };
  }

  const assertion = response as AuthenticatorAssertionResponse;
  return {
    ...common,
    response: {
      clientDataJSON: bufferToBase64Url(assertion.clientDataJSON),
      authenticatorData: bufferToBase64Url(assertion.authenticatorData),
      signature: bufferToBase64Url(assertion.signature),
      userHandle: assertion.userHandle ? bufferToBase64Url(assertion.userHandle) : null,
    },
  };
};

const registrationOptions = (options: any): PublicKeyCredentialCreationOptions => ({
  ...options,
  challenge: base64UrlToBuffer(options.challenge),
  user: { ...options.user, id: base64UrlToBuffer(options.user.id) },
  excludeCredentials: options.excludeCredentials?.map((credential: any) => ({
    ...credential,
    id: base64UrlToBuffer(credential.id),
  })),
});

const authenticationOptions = (options: any): PublicKeyCredentialRequestOptions => ({
  ...options,
  challenge: base64UrlToBuffer(options.challenge),
  allowCredentials: options.allowCredentials?.map((credential: any) => ({
    ...credential,
    id: base64UrlToBuffer(credential.id),
  })),
});

export const isPlatformPasskeyAvailable = async (): Promise<boolean> => {
  if (!window.isSecureContext || !window.PublicKeyCredential || !navigator.credentials) return false;
  return window.PublicKeyCredential.isUserVerifyingPlatformAuthenticatorAvailable();
};

export const fetchPasskeySlots = async (): Promise<PasskeySlotsResponse> => {
  return apiClient.get('/auth/passkeys/slots');
};

/**
 * Perform step-up biometric verification of an existing authorized researcher
 * to approve registering an additional person's fingerprint.
 */
export const authorizePasskeyEnrollment = async (): Promise<{ authorized: boolean; authorized_by: string }> => {
  const options = await apiClient.post('/auth/passkeys/authentication/options');
  const credential = (await navigator.credentials.get({
    publicKey: authenticationOptions(options),
  })) as PublicKeyCredential | null;
  if (!credential) throw new Error('Biometric authorization was cancelled or failed.');
  return apiClient.post('/auth/passkeys/authorize-enrollment', serialiseCredential(credential));
};

/**
 * Enroll a new researcher's fingerprint into a specific slot.
 */
export const enrollPlatformPasskey = async (
  personName: string,
  slotNumber?: number
): Promise<{ enrolled: boolean; slot: number; person_name: string; total_enrolled: number }> => {
  const options = await apiClient.post('/auth/passkeys/registration/options');
  const credential = (await navigator.credentials.create({
    publicKey: registrationOptions(options),
  })) as PublicKeyCredential | null;
  if (!credential) throw new Error('No fingerprint passkey was created.');

  return apiClient.post('/auth/passkeys/registration/verify', {
    credential: serialiseCredential(credential),
    person_name: personName,
    slot_number: slotNumber,
  });
};

/**
 * Remove an enrolled fingerprint slot.
 */
export const deletePasskeySlot = async (credentialId: string): Promise<void> => {
  await apiClient.post('/auth/passkeys/delete', { credential_id: credentialId });
};

/**
 * Sign in using any of the 3 enrolled fingerprints.
 */
export const authenticateWithPlatformPasskey = async (): Promise<{
  authenticated: boolean;
  user: string;
  person_name?: string;
  slot_number?: number;
}> => {
  const options = await apiClient.post('/auth/passkeys/authentication/options');
  const credential = (await navigator.credentials.get({
    publicKey: authenticationOptions(options),
  })) as PublicKeyCredential | null;
  if (!credential) throw new Error('No passkey assertion was returned.');
  return apiClient.post('/auth/passkeys/authentication/verify', serialiseCredential(credential));
};

export const describePasskeyError = (error: unknown, fallback: string): string => {
  if (error instanceof DOMException && error.name === 'NotAllowedError') {
    return 'Touch ID was cancelled. You can try again or sign in with your password.';
  }
  if (error instanceof DOMException && error.name === 'NotSupportedError') {
    return 'This browser or device does not support a platform passkey. Please sign in with your password.';
  }
  if (typeof error === 'object' && error !== null && 'response' in error) {
    const apiError = (error as any).response?.data?.error;
    if (apiError) return apiError;
  }
  return error instanceof Error ? error.message : fallback;
};
