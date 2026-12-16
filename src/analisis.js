/* Informe de grupos. Se lee un resultado versionado; el cálculo corre en Python local. */
(function(){
  'use strict';
  const comparisons=[['sexo_genotipo','S · Entre sexos dentro de cada genotipo',['S-g']],['sexo','S-G · Entre sexos (global)',['S']],
    ['genotipo','Comparaciones entre genotipos · G',['G']],
    ['hembras','Genotipos en hembras · G-H',['G-H']],['machos','Genotipos en machos · G-M',['G-M']],
    ['interaccion','Interacción sexo × genotipo · I',['I']],['omnibus','Diferencias entre grupos · O',['O']]];
  const methods={residual_BY:'Residual · BY',correlacion_cruzada:'Correlación cruzada',residual_BH:'Residual · BH, sensibilidad'};
  function nombreContraste(data,row){
    const name=data.contrastes[row.contraste].nombre;
    if(row.rol==='S')return name.replace(/^S · /,'S-G · Entre sexos · ');
    if(row.rol==='S-g')return 'S · '+name.replace(/^Sexo en /,'Entre sexos en ');
    return name;
  }
  function filtrar(data, filters){
    if(data.estado!=='vigente')return [];
    const alpha=Number(filters.alpha);
    const roles=comparisons.find(([id])=>id===filters.comparison)?.[2];
    return data.resultados.filter(row=>{
      const context=data.contextos[row.contexto],population=data.poblaciones[row.poblacion];
      return Number.isFinite(row.p)&&row.p<alpha&&row.ic95?.length===2&&
        (!filters.comparison||roles?.includes(row.rol))&&
        (!filters.index||population.indice===filters.index)&&(!filters.population||row.poblacion===filters.population)&&
        (!filters.stimulus||context.estimulo===filters.stimulus)&&(!filters.metric||row.metrica===filters.metric)&&
        (!filters.method||(filters.method==='principal'?!context.sensibilidad:context.metodo===filters.method));
    }).sort((a,b)=>(filters.order==='asc'?a.p-b.p:b.p-a.p)||a.contexto.localeCompare(b.contexto)||a.contraste-b.contraste);
  }
  function csv(data,rows){
    const lines=[['apartado','contraste','red_indice_categoria','estimulo_condicion','metodo','metrica','n_individuos','n_por_grupo',
      'p_nominal','efecto','tipo_efecto','IC95_inferior','IC95_superior','q_BH','prueba','resolucion_p','base_sha256','fecha_utc']];
    for(const r of rows)lines.push([r.rol==='S-g'?'S':r.rol==='S'?'S-G':r.rol,nombreContraste(data,r),data.poblaciones[r.poblacion].nombre,
      data.contextos[r.contexto].nombre,methods[data.contextos[r.contexto].metodo],data.metricas[r.metrica],r.n,
      Object.entries(r.n_grupos).map(([k,n])=>k+': '+n).join('; '),r.p,r.efecto,r.rol==='O'?'eta cuadrado':'diferencia de medias',
      ...r.ic95,r.q_BH,r.prueba,r.resolucion_p,data.fuentes.base,data.fecha_utc]);
    const cell=value=>'"'+String(value??'').replaceAll('"','""')+'"';
    return '\ufeff'+lines.map(line=>line.map(cell).join(',')).join('\r\n');
  }
  if(typeof module!=='undefined'&&module.exports){module.exports={filtrar,csv};return;}
  const el=id=>document.getElementById(id);
  if(!el('analisis'))return;
  const browserEngine=window.NeuroAnalysisBrowser;
  let data=browserEngine?.guardado()||JSON.parse(el('analysis-data').textContent),state=null,online=false,busy=false,ownJob=null,failed=false,browserBusy=false;
  let limit=50;
  const controlIds=['Alpha','Comparison','Index','Population','Stimulus','Method','Metric','Order'];
  const fmt=(number,digits=4)=>Number.isFinite(number)?number.toLocaleString('es-CL',{maximumSignificantDigits:digits}):'—';
  function node(tag,text,className){const element=document.createElement(tag);if(text!==undefined)element.textContent=text;if(className)element.className=className;return element;}
  function filters(){return Object.fromEntries(controlIds.map(key=>[key.toLowerCase(),el('analysis'+key).value]));}
  function options(){
    for(const [id,values] of [['analysisMetric',data.metricas||{}],['analysisPopulation',data.poblaciones||{}]]){
      const select=el(id),value=select.value;
      while(select.options.length>1)select.remove(1);
      for(const [key,item] of Object.entries(values)){
        if(id==='analysisPopulation'&&el('analysisIndex').value&&item.indice!==el('analysisIndex').value)continue;
        const option=node('option',typeof item==='string'?item:item.nombre);option.value=key;select.append(option);
      }
      select.value=[...select.options].some(option=>option.value===value)?value:'';
    }
  }
  function status(message,error=false){el('analysisStatus').hidden=!message;el('analysisStatus').textContent=message;el('analysisStatus').classList.toggle('error',error);}
  function buttonState(){
    busy=browserBusy||Boolean(state?.tarea&&['subiendo','procesando'].includes(state.tarea.estado));
    el('analysisRun').disabled=(!online&&!browserEngine?.disponible)||busy||data.estado==='sin_base';
    el('analysisRun').textContent=busy?'Calculando…':'Recalcular análisis';
  }
  function table(rows){
    const scroll=node('div',undefined,'analysis-scroll'),table=node('table'),head=node('thead'),tr=node('tr');
    for(const title of ['Contraste / métrica','Red / índice / categoría','Estímulo / método','n disponible','p nominal','Efecto','IC95']){
      const th=node('th',title);th.scope='col';tr.append(th);
    }
    head.append(tr);table.append(head);
    const body=node('tbody');
    for(const r of rows.slice(0,limit)){
      const tr=node('tr');tr.dataset.p=String(r.p);tr.dataset.role=r.rol;tr.dataset.population=r.poblacion;
      const contrast=node('td',data.metricas[r.metrica]);contrast.append(node('small',nombreContraste(data,r)));
      const stimulus=node('td',data.contextos[r.contexto].nombre);stimulus.append(node('small',methods[data.contextos[r.contexto].metodo]));
      const n=node('td',String(r.n),'analysis-n');n.append(node('small',Object.entries(r.n_grupos).map(([key,value])=>key+': '+value).join(' · ')));
      const p=node('td',fmt(r.p));p.title=r.prueba+(r.resolucion_p?' · resolución '+fmt(r.resolucion_p):'');
      const effect=node('td',(r.rol==='O'?'η² = ':'Δ = ')+fmt(r.efecto));
      tr.append(contrast,node('td',data.poblaciones[r.poblacion].nombre),stimulus,n,p,effect,node('td','['+r.ic95.map(v=>fmt(v)).join('; ')+']'));
      body.append(tr);
    }
    table.append(body);scroll.append(table);return scroll;
  }
  function render(){
    options();
    const rows=filtrar(data,filters()),valid=data.estado==='vigente';
    el('analysisCsv').disabled=!valid||!rows.length;el('analysisPrint').disabled=!valid;
    el('analysisSummary').replaceChildren();el('analysisResults').replaceChildren();
    el('analysisSource').textContent=valid?'Base procesada SHA-256: '+data.fuentes.base+' · Cálculo: '+new Date(data.fecha_utc).toLocaleString('es-CL')+' · Semilla: '+data.fuentes.semilla:'';
    if(!valid){el('analysisSelection').textContent='';status(data.mensaje||'Pulsa Recalcular análisis.');return;}
    for(const [value,label] of [[Object.keys(data.muestras).length,'individuos en la base'],[data.resumen.planificados,'contrastes planificados'],
      [data.resumen.estimables,'contrastes estimables'],[rows.length,'resultados relevantes en esta selección'],[data.resumen.ajustados_005,'con q BH < 0,05 · toda la búsqueda']]){
      const item=node('div');item.append(node('strong',value.toLocaleString('es-CL')),node('span',label));el('analysisSummary').append(item);
    }
    const choices=controlIds.filter(k=>k!=='Order').map(k=>el('analysis'+k).selectedOptions[0]?.textContent).filter(Boolean);
    el('analysisSelection').textContent='Selección: '+choices.join(' · ')+'. Orden por p '+(el('analysisOrder').value==='desc'?'descendente':'ascendente')+'. n = individuos, no células.';
    if(!busy&&!failed)status('');
    const title=comparisons.find(([id])=>id===el('analysisComparison').value)?.[1]||'Resultados relevantes';
    const section=node('section',undefined,'analysis-group');section.id='analysis-table';
    section.append(node('h3',title),node('p',rows.length+' resultados con p nominal < '+fmt(Number(el('analysisAlpha').value)), 'muted'));
    if(rows.length){
        const best=rows.reduce((a,b)=>a.p<=b.p?a:b),globalCount=rows.filter(row=>row.poblacion==='global').length;
        section.append(node('p',globalCount+' resultados en la red global y '+(rows.length-globalCount)+' en subredes por índice. '+
          'El menor p nominal de esta selección corresponde a '+data.metricas[best.metrica]+' en '+data.poblaciones[best.poblacion].nombre+
          ' · '+data.contextos[best.contexto].nombre+' ('+methods[data.contextos[best.contexto].metodo]+'): '+
          nombreContraste(data,best)+', p = '+fmt(best.p)+', n = '+best.n+', '+(best.rol==='O'?'η²':'Δ')+' = '+fmt(best.efecto)+
          ', IC95 ['+best.ic95.map(v=>fmt(v)).join('; ')+'].','muted'));
    }else section.append(node('p','No hay resultados que pasen el filtro en esta selección.'));
    section.append(table(rows));
    if(rows.length>limit){
      const more=node('button','Mostrar los '+rows.length+' resultados','no-print');more.type='button';
      more.onclick=()=>{limit=rows.length;render();};section.append(more);
    }
    el('analysisResults').append(section);
  }
  async function api(path,method='GET'){
    const response=await fetch(path,{method,cache:'no-store',headers:method==='GET'?{}:{'X-Neuro-Token':state?.token||''}});
    const value=await response.json();if(!response.ok)throw Error(value.error||'No se pudo completar el análisis.');return value;
  }
  let completedJob=null;
  async function connect(){
    if(browserBusy)return;
    if(location.protocol==='file:'){online=false;buttonState();return;}
    try{
      state=await api('/api/estado');online=true;buttonState();
      const job=state.tarea;
      if(busy){
        status(job.tipo==='analisis'?'Calculando todas las combinaciones sobre la base procesada…':job.mensaje);
        el('analysisLog').hidden=job.tipo!=='analisis';el('analysisLog').textContent=job.log;
      }else if(job?.estado==='error'&&job.id===ownJob){
        failed=true;status(job.mensaje,true);el('analysisLog').textContent=job.log;ownJob=null;
      }else if(!busy&&completedJob!==(job?.id||'inicial')){
        completedJob=job?.id||'inicial';failed=false;data=await api('/api/analisis');render();
      }
    }catch(error){online=false;buttonState();if(ownJob)status('Se perdió la conexión durante el cálculo. Vuelve a pulsar Recalcular análisis para intentarlo desde el navegador.',true);}
  }
  for(const key of controlIds)el('analysis'+key).addEventListener('change',()=>{limit=50;render();});
  el('analysisRun').onclick=async()=>{
    if(busy)return;
    failed=false;el('analysisRun').disabled=true;
    if(!online&&browserEngine?.disponible){
      browserBusy=true;buttonState();status('Preparando el cálculo…');
      el('analysisLog').hidden=false;el('analysisLog').textContent='';
      try{
        data=await browserEngine.calcular(message=>{
          status(message);el('analysisLog').textContent=(el('analysisLog').textContent+'\n'+message).split('\n').slice(-12).join('\n');
        });
        render();status('Cálculo completado.');
      }catch(error){failed=true;status(error.message,true);}
      finally{browserBusy=false;buttonState();}
      return;
    }
    try{state=await api('/api/analizar','POST');ownJob=state.tarea.id;buttonState();status('Calculando todas las combinaciones sobre la base procesada…');}
    catch(error){status(error.message,true);buttonState();}
  };
  el('analysisCsv').onclick=()=>{
    const url=URL.createObjectURL(new Blob([csv(data,filtrar(data,filters()))],{type:'text/csv;charset=utf-8'}));
    const link=node('a');link.href=url;link.download='resultados_relevantes_topologia.csv';link.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
  };
  el('analysisPrint').onclick=()=>{
    limit=Infinity;
    render();document.body.classList.add('analysis-print');window.print();
  };
  window.addEventListener('afterprint',()=>document.body.classList.remove('analysis-print'));
  render();connect();setInterval(connect,2500);
})();
