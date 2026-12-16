/* Python y SciPy se ejecutan en este trabajador; la página sigue respondiendo. */
'use strict';
let runtime=null;
const progress=message=>postMessage({tipo:'progreso',mensaje:String(message)});
self.onmessage=async event=>{
  try{
    const config=event.data;
    if(!runtime){
      progress('Cargando Python para recalcular en el navegador…');
      importScripts(config.motor+'pyodide.js');
      runtime=await loadPyodide({indexURL:config.motor,stdout:progress,stderr:progress});
      progress('Cargando las herramientas estadísticas…');
      await runtime.loadPackage(['numpy','scipy'],{messageCallback:()=>{},errorCallback:progress});
    }
    runtime.FS.mkdirTree('/laboratorio/scripts');
    for(const [name,code] of Object.entries(config.modulos))runtime.FS.writeFile('/laboratorio/scripts/'+name,code);
    const bytes=Uint8Array.from(atob(config.entrada),c=>c.charCodeAt(0));
    const input=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
    runtime.globals.set('_analisis_entrada',input);
    runtime.globals.set('_analisis_fuentes',JSON.stringify(config.fuentes));
    const result=await runtime.runPythonAsync(`
import sys
if '/laboratorio/scripts' not in sys.path:
    sys.path.insert(0, '/laboratorio/scripts')
from analisis_web import ejecutar
ejecutar(_analisis_entrada, _analisis_fuentes)
`);
    postMessage({tipo:'resultado',resultado:JSON.parse(result)});
  }catch(error){
    postMessage({tipo:'error',mensaje:error.message||String(error)});
  }
};
