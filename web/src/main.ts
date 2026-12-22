import './theme.css';
import { mount } from 'svelte';
import App from './App.svelte';
import { captureViewer } from './lib/bundle';

// Before anything changes the document: an exported bundle's viewer.html
// is this page as served.
captureViewer();

mount(App, { target: document.getElementById('app')! });
