import { initializeApp } from 'https://www.gstatic.com/firebasejs/10.12.2/firebase-app.js';
import * as fs from 'https://www.gstatic.com/firebasejs/10.12.2/firebase-firestore.js';
import * as au from 'https://www.gstatic.com/firebasejs/10.12.2/firebase-auth.js';

// Firebase console > Project settings > Your apps > Web app.
// These values are not secrets; the Firestore rules are what protect the data.
const firebaseConfig = {
  apiKey: "AIzaSyATld0TI-1pfOiWTslCeS9dY6edHevD_K4",
  authDomain: "the-terminal-db025.firebaseapp.com",
  projectId: "the-terminal-db025",
  storageBucket: "the-terminal-db025.firebasestorage.app",
  messagingSenderId: "190469670460",
  appId: "1:190469670460:web:9f45d94a4f28267cf2a539",
  measurementId: "G-CVW354H5F6"
};


// One id per game. Start a new game by changing this; old games stay as archives.
export const GAME_ID = 'game-1';

const app = initializeApp(firebaseConfig);
export const db = fs.getFirestore(app);
export const auth = au.getAuth(app);
export { fs, au };

// ---- Courtesy filter (browser-side only: anyone can bypass it) ----
// Add your own lowercase terms. Matching is on normalized text, so "b@d  w0rd" is caught,
// but short terms will also hit inside innocent words. Keep the list targeted.
const BLOCKLIST = [];
const LEET = { 0: 'o', 1: 'i', 3: 'e', 4: 'a', 5: 's', 7: 't', '@': 'a', $: 's', '!': 'i' };
const norm = (s) =>
  s.toLowerCase().replace(/[013457@$!]/g, (c) => LEET[c]).replace(/[^a-z]/g, '').replace(/(.)\1+/g, '$1');
const BLOCK = BLOCKLIST.map(norm).filter(Boolean);
export const isClean = (t) => { const n = norm(t); return !BLOCK.some((w) => n.includes(w)); };

// ---- DOM helpers (textContent only, so player text can never inject HTML) ----
export const safeColor = (c) => (/^#[0-9a-f]{6}$/i.test(c) ? c : '#888888');
export const el = (tag, props = {}, ...kids) => {
  const e = Object.assign(document.createElement(tag), props);
  e.append(...kids);
  return e;
};
