const V="mcjs-2",F=["./","index.html","motor.js","manifest.webmanifest","icons/icon-192.png","icons/icon-512.png"];
self.addEventListener("install",(e)=>{e.waitUntil(caches.open(V).then((c)=>c.addAll(F)));self.skipWaiting()});
self.addEventListener("activate",(e)=>{e.waitUntil(caches.keys().then((k)=>Promise.all(k.filter((x)=>x!==V).map((x)=>caches.delete(x)))).then(()=>self.clients.claim()))});
self.addEventListener("fetch",(e)=>{const r=e.request;if(r.method!=="GET"||new URL(r.url).origin!==location.origin)return;
e.respondWith(fetch(r).then((n)=>{if(n.ok)caches.open(V).then((c)=>c.put(r,n.clone()));return n}).catch(()=>caches.match(r,{ignoreSearch:true}).then((h)=>h||caches.match("index.html"))))});
