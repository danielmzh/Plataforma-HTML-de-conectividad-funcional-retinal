'use strict';
// Selección verificable antes de transferir: nunca se envía el resto de la carpeta.
function seleccionarEntradas(files, chirpRaw=6){
  if(!Number.isInteger(chirpRaw)||chirpRaw<1||chirpRaw>9999)throw Error('Selecciona un raw de chirp válido.');
  const entries=Array.from(files).map(file=>({file,path:file.webkitRelativePath||file.name}));
  function unique(candidates,label){
    if(candidates.length!==1)throw Error(`${label}: ${candidates.length?'hay varios archivos candidatos; selecciona una carpeta con un único sorting':'falta el archivo requerido'}.`);
    return candidates[0];
  }
  const result=[];
  for(const [protocol,raw] of [['chirp',chirpRaw],['barras',8],['tablero',9],['imagenes',10]]){
    const rawName='datos'+String(raw).padStart(4,'0');
    const rawPattern=new RegExp('(?:^|[_/])'+rawName+'(?:[._/]|$)');
    for(const ext of ['hdf5','csv']){
      const normalized=entries.filter(e=>e.path.split('/').length<=2&&e.file.name===`${protocol}.${ext}`);
      const candidates=normalized.length?normalized:entries.filter(e=>ext==='hdf5'
        ? /(?:^|\/)sorting\/.+\.hdf5$/i.test(e.path)&&rawPattern.test(e.path)
        : e.path.includes(`/sync/${rawName}/`)&&/^event_list.*\.csv$/i.test(e.file.name)&&!e.file.name.includes('photodiode'));
      const entry=unique(candidates,`${protocol} · ${ext} (raw ${raw})`);
      result.push({...entry,name:`${protocol}.${ext}`});
    }
  }
  const normalized=entries.filter(e=>e.file.name==='coordenadas.csv'&&e.path.split('/').length<=2);
  const coords=unique(normalized.length?normalized:entries.filter(e=>/_unit_coordinates\.csv$/i.test(e.file.name)&&e.path.split('/').length<=2),'Coordenadas');
  result.push({...coords,name:'coordenadas.csv'});
  return result;
}

async function calcularHuellas(entries,onProgress=()=>{}){
  const hashes={};
  if(!globalThis.crypto?.subtle)return hashes;
  for(const entry of entries.filter(e=>e.name.endsWith('.hdf5'))){
    // Los archivos grandes se verifican por streaming en Python antes de incorporarlos.
    if(entry.file.size>128*1024*1024)continue;
    onProgress(entry.name);
    const digest=await crypto.subtle.digest('SHA-256',await entry.file.arrayBuffer());
    hashes[entry.name]=Array.from(new Uint8Array(digest),b=>b.toString(16).padStart(2,'0')).join('');
  }
  return hashes;
}

if(typeof module!=='undefined'&&module.exports){
  module.exports={seleccionarEntradas,calcularHuellas};
}else{
  (function iniciarImportacion(){
    const el=id=>document.getElementById(id);
    let token=null,available=false,selected=[],job=null,timer=null,transferring=false,known=[];
    const form=el('importForm'),progress=el('importProgress');
    if(location.hash==='#importar')document.querySelector('#importar > details').open=true;
    function running(){return transferring||job&&['subiendo','procesando'].includes(job.estado);}
    function controls(){
      for(const field of form.querySelectorAll('input,select'))field.disabled=Boolean(running());
      el('importSubmit').disabled=!available||Boolean(running())||selected.length!==9;
      el('importRecalculate').disabled=!available||Boolean(running());
      el('importReconnect').hidden=available||location.protocol==='file:';
      el('importCancel').hidden=!available||job?.estado!=='subiendo'||transferring;
      el('importClose').hidden=!available;
      el('importClose').disabled=Boolean(running());
    }
    async function api(path,method='GET',body){
      const headers={};
      if(method!=='GET')headers['X-Neuro-Token']=token;
      if(body&&!(body instanceof File)){headers['Content-Type']='application/json';body=JSON.stringify(body);}
      const response=await fetch(path,{method,headers,body,cache:'no-store'});
      const data=await response.json();
      if(!response.ok){const error=Error(data.error||'No se pudo completar la solicitud.');error.codigo=data.codigo;throw error;}
      return data;
    }
    function message(text,error=false){
      el('importTask').hidden=false;
      el('importStatus').textContent=text;
      el('importStatus').classList.toggle('error',error);
    }
    function render(data){
      token=data.token;known=data.muestras;available=true;job=data.tarea;
      if(data.genotipos){
        el('importGenotypes').replaceChildren(...data.genotipos.map(name=>{
          const option=document.createElement('option');option.value=name;return option;
        }));
      }
      el('importConnection').textContent='Laboratorio listo. Selecciona la carpeta para importar sus datos a esta base.';
      if(job){
        message(job.mensaje,job.estado==='error');
        el('importLog').textContent=job.log;
        if(job.estado==='completo'){
          progress.hidden=false;progress.max=100;progress.value=100;
          el('importPercent').textContent='100% · Completado';
        }else if(job.estado==='procesando'){
          progress.hidden=false;
          if(typeof job.progreso==='number'){
            progress.max=100;progress.value=job.progreso;
            el('importPercent').textContent=`${Math.round(job.progreso)}%${job.etapa?` · ${job.etapa}`:''}`;
          }else{
            progress.removeAttribute('value');
            el('importPercent').textContent=job.etapa||'Procesando…';
          }
        }else{
          progress.hidden=job.estado!=='subiendo';
          if(job.estado!=='subiendo')el('importPercent').textContent='';
        }
        el('importReload').hidden=job.estado!=='completo';
      }else{
        el('importPercent').textContent='';
      }
      controls();
    }
    function pollLater(){
      clearTimeout(timer);
      if(job&&['subiendo','procesando'].includes(job.estado))timer=setTimeout(connect,1500);
    }
    async function connect(){
      if(!['http:','https:'].includes(location.protocol))return;
      try{render(await api('/api/estado'));pollLater();}
      catch(error){
        available=false;controls();
        el('importConnection').textContent='El laboratorio está desconectado. Vuelve a ejecutar «abrir_laboratorio.sh» (Linux/macOS) o «abrir_laboratorio.bat» (Windows) para continuar desde la página.';
        if(job){message('Se perdió la conexión. El cálculo puede seguir activo; vuelve a conectar para consultar su estado.',true);timer=setTimeout(connect,3000);}
      }
    }
    function preview(){
      selected=[];el('importPreview').replaceChildren();el('importPreview').hidden=true;
      const files=el('importFolder').files;
      if(!files.length){controls();return;}
      try{
        selected=seleccionarEntradas(files,Number(el('importChirpRaw').value));
        const table=document.createElement('table'),head=table.createTHead().insertRow();
        for(const name of ['Entrada','Archivo seleccionado','Tamaño']){const th=document.createElement('th');th.textContent=name;head.append(th);}
        const body=table.createTBody();
        for(const entry of selected){const row=body.insertRow();for(const text of [entry.name,entry.path,`${(entry.file.size/1024/1024).toFixed(2)} MB`])row.insertCell().textContent=text;}
        el('importPreview').append(table);el('importPreview').hidden=false;
        el('importPreviewNote').textContent='Nueve entradas detectadas. Completa los metadatos y pulsa Importar y procesar.';
        el('importPreviewNote').classList.remove('error');
      }catch(error){el('importPreviewNote').textContent=error.message;el('importPreviewNote').classList.add('error');}
      controls();
    }
    el('importFolder').addEventListener('change',()=>{
      const first=el('importFolder').files[0];
      if(first){el('importId').value=(first.webkitRelativePath||'').split('/')[0];el('importIndividual').value='';}
      preview();
    });
    el('importChirpRaw').addEventListener('input',preview);
    form.addEventListener('submit',async event=>{
      event.preventDefault();
      if(!available||running()||selected.length!==9||!form.reportValidity())return;
      const id=el('importId').value.trim();
      if(known.some(name=>name.trim().toLowerCase()===id.toLowerCase())){message(`La preparación ${id} ya existe. No se guardó otra copia. Usa Recalcular base para actualizar sus resultados.`,true);return;}
      const metadata={id,genotipo:el('importGenotype').value.trim(),sexo:el('importSex').value,
        individuo:el('importIndividual').value.trim(),edad:el('importAge').value===''?null:Number(el('importAge').value),
        chirp_raw:Number(el('importChirpRaw').value)};
      let created=null;
      transferring=true;controls();clearTimeout(timer);
      try{
        el('importReload').hidden=true;progress.hidden=false;progress.removeAttribute('value');
        el('importPercent').textContent='Comprobando duplicados…';
        message('Comprobando si los datos ya existen…');
        metadata.huellas=await calcularHuellas(selected,name=>message(`Comprobando duplicados: ${name}`));
        const data=await api('/api/importar','POST',metadata);created=data.tarea.id;render(data);
        progress.hidden=false;progress.max=9;progress.value=0;
        el('importPercent').textContent='Subiendo 0/9 (0%)';
        for(const [i,entry] of selected.entries()){
          message(`Transfiriendo ${i+1}/9: ${entry.file.name}`);
          await api(`/api/archivo?tarea=${created}&nombre=${encodeURIComponent(entry.name)}`,'PUT',entry.file);
          progress.value=i+1;
          el('importPercent').textContent=`Subiendo ${i+1}/9 (${Math.round((i+1)*100/9)}%)`;
        }
        render(await api(`/api/procesar?tarea=${created}`,'POST',{}));
      }catch(error){
        if(created){
          try{
            const current=await api('/api/estado');
            render(current.tarea?.id===created&&current.tarea.estado==='subiendo'
              ?await api(`/api/importar?tarea=${created}`,'DELETE'):current);
          }catch(ignored){/* Volver a consultar el estado si se perdió la conexión. */}
        }
        message(error.message,true);progress.hidden=true;el('importPercent').textContent='';
      }finally{transferring=false;controls();pollLater();}
    });
    el('importRecalculate').addEventListener('click',async()=>{
      if(!available||running())return;
      transferring=true;controls();
      try{render(await api('/api/recalcular','POST',{}));}
      catch(error){message(error.message,true);}
      finally{transferring=false;controls();pollLater();}
    });
    el('importCancel').addEventListener('click',async()=>{
      try{render(await api(`/api/importar?tarea=${job.id}`,'DELETE'));clearTimeout(timer);}
      catch(error){message(error.message,true);}
    });
    el('importReconnect').addEventListener('click',connect);
    el('importReload').addEventListener('click',()=>location.reload());
    el('importClose').addEventListener('click',async()=>{
      if(!available||running())return;
      try{
        await api('/api/cerrar','POST',{});
        clearTimeout(timer);available=false;job=null;controls();
        el('importReload').hidden=true;progress.hidden=true;el('importPercent').textContent='';
        el('importConnection').textContent='Laboratorio cerrado. Para volver a importar, ejecuta «abrir_laboratorio.sh» (Linux/macOS) o «abrir_laboratorio.bat» (Windows).';
        message('Puedes cerrar esta pestaña. Los resultados quedaron guardados.');
      }catch(error){message(error.message,true);}
    });
    controls();
    connect();
  })();
}
