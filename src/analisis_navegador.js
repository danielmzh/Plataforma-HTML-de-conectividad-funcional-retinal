/* Alternativa al servidor local para un HTML abierto directamente. */
(function(){
  'use strict';
  const configElement=document.getElementById('analysis-browser-config');
  const workerElement=document.getElementById('analysis-worker-code');
  if(!configElement||!workerElement)return;
  const config=JSON.parse(configElement.textContent),storageKey='neuro-analisis-navegador';
  let worker=null,running=false;
  function guardado(){
    try{
      const saved=JSON.parse(localStorage.getItem(storageKey)||'null');
      return saved?.firma===config.firma&&saved.resultado?.estado==='vigente'?saved.resultado:null;
    }catch(error){return null;}
  }
  async function calcular(onProgress=()=>{}){
    if(running)throw Error('Ya hay un cálculo en curso.');
    running=true;
    try{
      if(!worker){
        const url=URL.createObjectURL(new Blob([workerElement.textContent],{type:'text/javascript'}));
        worker=new Worker(url);setTimeout(()=>URL.revokeObjectURL(url),1000);
      }
      const result=await new Promise((resolve,reject)=>{
        worker.onmessage=event=>{
          const message=event.data;
          if(message.tipo==='progreso')onProgress(message.mensaje);
          if(message.tipo==='resultado')resolve(message.resultado);
          if(message.tipo==='error')reject(Error(message.mensaje));
        };
        worker.onerror=event=>{event.preventDefault();reject(Error(event.message||'No se pudo iniciar el cálculo en el navegador.'));};
        worker.postMessage(config);
      });
      try{localStorage.setItem(storageKey,JSON.stringify({firma:config.firma,resultado:result}));}catch(error){/* La consulta sigue disponible si el almacenamiento está deshabilitado. */}
      return result;
    }catch(error){
      worker?.terminate();worker=null;
      throw Error('No se pudo completar el cálculo en el navegador. Comprueba la conexión para cargar Python y vuelve a intentarlo. '+error.message);
    }finally{running=false;}
  }
  window.NeuroAnalysisBrowser={disponible:typeof Worker!=='undefined'&&typeof WebAssembly!=='undefined',guardado,calcular};
})();
