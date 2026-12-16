'use strict';
const DATA=JSON.parse(document.getElementById('neuro-data').textContent);
const $=id=>document.getElementById(id);
const METHOD_NAMES={residual_BH:'Pearson residual · BH',residual_BY:'Pearson residual · BY',correlacion_cruzada:'Correlación cruzada · BY',residual_local_BH:'Pearson residual local · BH',residual_acumulado_BY:'Pearson residual acumulado · BY'};
const PROTOCOL_NAMES={chirp:'Chirp',tablero:'Tablero',barras:'Barras',imagenes:'Imágenes'};
const cuts={PI:[-.33,.33],TI_ON:[-.33,.33],TI_OFF:[-.33,.33]};
const CELL_TYPES={PI:['OFF','ON–OFF','ON'],TI_ON:['Sostenida','Intermedia','Transiente'],TI_OFF:['Sostenida','Intermedia','Transiente']};
const INDEX_NAMES={PI:'Polaridad · PI',TI_ON:'Transiencia · ON',TI_OFF:'Transiencia · OFF'};
const GRAPH_STYLE={outline:'#000000',outlineWidth:2,internal:'#16803c',positive:'#3977a5',negative:'#bb5a49'};
const ORBIT_STYLE={electrodeRadius:1.7,neuronRadius:3,radius:12,spacingScale:1.08};
const MATRIX_STYLE={left:90,top:50,size:500,missing:'#b9c2c9'};
const matrixRasters=new WeakMap();
const topologyCache=new WeakMap();
let graph=null, timer=null, hover=[];
let globalMethod='residual_BY',chirpGlobalMethod=DATA.config.chirp_condition_default_method??'residual_BH',previousView='static';
let matrixHover=null;
let playbackTime=null,playbackAnchor=null,stimulusVideoUrl=null,stimulusVideoKey=null;
const canvas=$('network'),ctx=canvas.getContext('2d');
const fmt=(v,n=3)=>v===null||v===undefined?'Sin respuesta':Number(v).toFixed(n);
const text=(tag,value,className)=>{const e=document.createElement(tag);e.textContent=value;if(className)e.className=className;return e;};
function options(select,entries,preferred){select.replaceChildren();for(const [value,label] of entries)select.add(new Option(label,value));if(entries.some(e=>e[0]===preferred))select.value=preferred;}
function conditionName(c){return DATA.config.chirp_condition_labels?.[c]??(c==='completo'?'Completo':/^.*_\d+$/.test(c)?`${Number(c.split('_').at(-1))}°`:c);}
function nodes(){return DATA.nodes[$('reg').value]?.[$('protocol').value] ?? [];}
function isChirpCondition(){return $('protocol').value==='chirp'&&$('condition').value!=='completo';}
function selectedGraph(){const base=DATA.graphs.find(g=>g.reg===$('reg').value&&g.protocol===$('protocol').value&&(g.condition===$('condition').value||isChirpCondition()&&g.condition==='completo'));return isChirpCondition()?base?.chirp_conditions?.[$('condition').value]:base;}
function methodPending(source){return !!source?.pending_methods?.includes($('method').value);}
function calculationPending(){return isMatrix()?false:isTemporal()?temporalPending():!!graph?.static_pending||methodPending(graph);}
function isTemporal(){return $('view').value!=='static';}
function matrixAvailable(){const matrix=graph?.residual_matrix,n=nodes().length;return !isTemporal()&&isChirpCondition()&&matrix?.values?.length===n&&matrix.values.every(row=>Array.isArray(row)&&row.length===n)&&matrix.estimable?.length===n;}
function isMatrix(){return $('layout').value==='matrix'&&matrixAvailable();}
function matrixPairEstimable(i,j){const matrix=graph?.residual_matrix;return matrix?.estimable?.[i]===true&&matrix.estimable[j]===true&&Number.isFinite(matrix.values[i][j]);}
function configureLayout(){
  const available=matrixAvailable(),option=[...$('layout').options].find(o=>o.value==='matrix');if(option)option.disabled=!available;
  if($('layout').value==='matrix'&&!available)$('layout').value='orbital';
  const matrix=isMatrix();$('method').disabled=matrix||isTemporal();$('edgeLegend').hidden=matrix;
  for(const id of ['colorIndex','colorMode','low','high','markInternal'])$(id).disabled=matrix;
  $('exportEdges').textContent=matrix?'Exportar correlaciones':'Exportar aristas';
}
function isPhaseView(){return $('view').value==='phase';}
function currentSelection(){const source=isTemporal()?currentFrame():graph;return source?.selections?.[$('method').value]??source?.selection??null;}
function currentDiagnostics(){const source=currentFrame()??graph;return source?.diagnostics_by_method?.[$('method').value]??source?.diagnostics??null;}
function correctionName(){return currentSelection()?.correction??($('method').value.endsWith('_BH')?'BH':'BY');}
function repetitionQ(){return currentSelection()?.alpha??DATA.config.residual_repetition_q??.05;}
function methodName(){return METHOD_NAMES[$('method').value];}
function isSegment(){return isPhaseView();}
function temporalFrames(){return DATA.config.temporal_contract==='local_residual_BH_and_prefix_residual_BY_v3'?(isPhaseView()?graph?.temporal_phase_frames:graph?.temporal_cumulative_frames)||[]:[];}
function currentFrame(){return isTemporal()?temporalFrames()[+$('frame').value]??null:null;}
function temporalPending(){return isTemporal()&&(!temporalFrames().length||methodPending(currentFrame()));}
function residualWindowDiagnostic(){
  if(DATA.config.static_test==='conditional_prefix_residual_covariance')return null;
  const reference=!isTemporal()&&isChirpCondition()?graph?.reference:null;if(!reference)return null;
  const counts=new Map(),bin=DATA.config.bin_s||.02;
  for(const [start,end] of reference.analysis_intervals){const length=Math.round((end-start)/bin);counts.set(length,(counts.get(length)||0)+1);}
  const full=currentSelection()?.test==='exact_full_trial_shuffle',blockSize=full?(reference.observed_trials??reference.trials):5;
  let combinations=1;
  for(const count of counts.values())for(let remaining=count;remaining>0;remaining-=blockSize){let permutations=1;for(let k=2;k<=Math.min(blockSize,remaining);k++)permutations*=k;combinations*=permutations;}
  const familyTests=isChirpCondition()?currentSelection().family_size:DATA.graphs.reduce((total,g)=>{const n=DATA.nodes[g.reg][g.protocol].length;return total+n*(n-1)/2;},0);
  return {combinations,minimumP:Math.min(1,2/combinations),familyTests,full};
}
function timelinePoints(){const frames=temporalFrames();return isSegment()&&frames.length?[...frames.map(f=>f.start),frames.at(-1).end]:frames.map(f=>f.end);}
function evaluatedCount(){return nodes().length;}
function edges(){if(!graph||calculationPending())return null;return isTemporal()?currentFrame()?.edges[$('method').value]??null:graph.static[$('method').value]??null;}
function playbackSettings(){const value=$('speed').value;return value.startsWith('blocks:')?{mode:'blocks',rate:Number(value.split(':')[1])}:{mode:'time',rate:Number(value)};}
function blockPosition(time){
  const points=timelinePoints();let index=0;
  while(index+1<points.length&&points[index+1]<=time)index++;
  const next=points[index+1];
  return index+(next!==undefined?Math.max(0,Math.min(1,(time-points[index])/(next-points[index]))):0);
}
function stimulusPlaybackRate(){
  const settings=playbackSettings();if(settings.mode==='time')return settings.rate;
  const points=timelinePoints(),index=Math.floor(blockPosition(playbackTime)),next=points[index+1];
  return next!==undefined?(next-points[index])*settings.rate:0;
}
function stop(){if(timer!==null)cancelAnimationFrame(timer);timer=null;playbackAnchor=null;$('stimulusVideo').pause();$('play').textContent='Reproducir';$('play').setAttribute('aria-pressed','false');}
function play(){
  if(timer!==null){stop();renderPlaybackClock();return;}
  const points=timelinePoints();if(points.length<2||temporalPending())return;
  if(playbackTime===null||playbackTime>=points.at(-1)){$('frame').value=0;renderFrame();}
  playbackAnchor={time:playbackTime,position:blockPosition(playbackTime),wall:performance.now(),...playbackSettings()};
  $('play').textContent='Pausar';$('play').setAttribute('aria-pressed','true');
  function tick(now){if(timer===null)return;if(updatePlayback(now)){stop();renderPlaybackClock();return;}timer=requestAnimationFrame(tick);}
  timer=requestAnimationFrame(tick);
}
function updatePlayback(now){
  const points=timelinePoints(),frames=temporalFrames(),first=points[0],last=points.at(-1);
  const elapsed=Math.max(0,now-playbackAnchor.wall)/1000;
  let ended;
  if(playbackAnchor.mode==='blocks'){
    const lastPosition=points.length-1,position=playbackAnchor.position+elapsed*playbackAnchor.rate;
    ended=position>=lastPosition&&!$('loop').checked;
    const current=position>=lastPosition?($('loop').checked?position%lastPosition:lastPosition):position;
    const index=Math.floor(current),next=points[index+1];
    playbackTime=points[index]+(next!==undefined?(current-index)*(next-points[index]):0);
  }else{
    const time=playbackAnchor.time+elapsed*playbackAnchor.rate;
    ended=time>=last&&!$('loop').checked;
    playbackTime=time>=last?($('loop').checked?first+(time-first)%(last-first):last):time;
  }
  // Acumulativa: último cálculo completado. Por corte: evento precalculado
  // que empieza en este instante, con todos sus datos y sin eventos anteriores.
  let index=0;while(index+1<frames.length&&points[index+1]<=playbackTime+1e-9)index++;
  if(index!==+$('frame').value){$('frame').value=index;renderFrame(true);}else renderPlaybackClock();
  return ended;
}
function renderPlaybackClock(){
  const {mode,rate}=playbackSettings(),label=rate.toLocaleString('es-CL');
  const speedNote=mode==='blocks'?`${label} ${rate===1?'bloque temporal':'bloques temporales'} por segundo real. Cada bloque termina en una frontera de fase anotada. El estímulo sigue el tiempo del registro.`:rate===1?'Tiempo real del estímulo: 1 segundo real = 1 segundo del registro.':`Velocidad ${label}×: 1 segundo real = ${label} segundos del registro. Estímulo y reloj avanzan juntos.`;
  if($('speedNote').textContent!==speedNote)$('speedNote').textContent=speedNote;
  if(isTemporal())$('frameLabel').textContent=Number.isFinite(playbackTime)?`Registro ${playbackTime.toFixed(2)} s · fase ${+$('frame').value+1}/${temporalFrames().length}`:'Cálculos por eventos pendientes';
  renderStimulus();
}
function stimulusKey(){return `${graph.reg}/${graph.protocol}/${graph.condition}`;}
function clearStimulusVideo(resetFile=true){
  const video=$('stimulusVideo');video.pause();video.removeAttribute('src');video.load();
  if(stimulusVideoUrl)URL.revokeObjectURL(stimulusVideoUrl);
  stimulusVideoUrl=null;stimulusVideoKey=null;if(resetFile)$('stimulusFile').value='';$('stimulusFileStatus').textContent='';
}
function renderStimulus(time=playbackTime){
  const visible=isTemporal()&&!temporalPending()&&$('showStimulus').checked;
  $('stimulusPreview').hidden=!visible;if(!visible||!Number.isFinite(time)){$('stimulusVideo').pause();return;}
  const stimulus=DATA.stimuli[graph.reg][graph.protocol],event=stimulus.events.find(e=>e.start<=time&&time<e.end);
  $('stimulusClock').textContent=`${time.toFixed(2)} s`;
  const video=$('stimulusVideo'),local=stimulusVideoUrl&&stimulusVideoKey===stimulusKey(),cv=$('stimulusCanvas');
  video.hidden=!local;cv.hidden=!!local;
  if(local){
    const seconds=time-Number($('stimulusOffset').value),valid=seconds>=0&&Number.isFinite(video.duration)&&seconds<=video.duration;
    if(!valid)video.pause();
    else{
      const rate=stimulusPlaybackRate(),playing=timer!==null&&rate>=.25&&rate<=16;
      if(!playing)video.pause();
      video.playbackRate=playing?rate:1;
      if(!video.seeking&&Math.abs(video.currentTime-seconds)>(playing ? .15 : .02))video.currentTime=seconds;
      if(playing&&video.paused&&!video.seeking)video.play().catch(()=>{});
    }
    video.style.visibility=valid?'visible':'hidden';
    $('stimulusLabel').textContent=valid?(event?`${event.phase} · ${event.description||graph.protocol}`:'Sin evento anotado'):'Tiempo fuera del vídeo cargado';
    $('stimulusSource').textContent='Vídeo local · sincronizado con el reloj del registro';return;
  }
  const c=cv.getContext('2d'),w=cv.width,h=cv.height,phase=event?.phase,progress=event?Math.max(0,Math.min(1,(time-event.start)/(event.end-event.start))):0;
  c.clearRect(0,0,w,h);c.fillStyle=phase==='ON'&&graph.protocol==='chirp'?'#ffffff':phase==='OFF'?'#000000':'#444b53';c.fillRect(0,0,w,h);
  let label='Sin evento anotado';
  if(event){
    label=`${phase} · ${event.repetition||event.description||PROTOCOL_NAMES[graph.protocol]}`;
    if(graph.protocol==='barras'&&phase==='ON'){
      const angle=Number(event.description.split('_').at(-1));c.save();c.translate(w/2,h/2);c.rotate(-angle*Math.PI/180);c.fillStyle='white';c.fillRect(-w/2+progress*w,-h,w*.13,h*2);c.restore();label=`Barra ${angle}° · ${phase}`;
    }else if(graph.protocol==='tablero'&&phase==='ON'){
      const frequency=event.description.match(/(\d+(?:[.,]\d+)?)\s*Hz/i),hz=frequency?Number(frequency[1].replace(',','.')):30;
      const frame=Math.floor((time-event.start)*hz+1e-8),size=8;
      for(let y=0;y<h;y+=size)for(let x=0;x<w;x+=size){
        let noise=Math.imul(frame+1,0x9e3779b1)^Math.imul(1+x/size+(y/size)*Math.ceil(w/size),0x85ebca6b);
        noise=Math.imul(noise^(noise>>>16),0x7feb352d);noise^=noise>>>15;
        c.fillStyle=noise&1?'#ffffff':'#000000';c.fillRect(x,y,size,size);
      }
      label=`Ruido blanco${frequency?` · ${hz} Hz`:''} · esquema ilustrativo`;
    }else if(graph.protocol==='imagenes'&&phase==='ON'){
      c.strokeStyle='#d5dce3';c.lineWidth=2;c.strokeRect(55,22,w-110,h-44);c.fillStyle='#ffffff';c.font='13px system-ui';c.textAlign='center';c.fillText('Imagen no disponible',w/2,h/2+4);
    }else if(graph.protocol==='chirp'&&!['ON','OFF'].includes(phase)){
      c.fillStyle='#ffffff';c.font='22px system-ui';c.textAlign='center';c.fillText(phase,w/2,h/2);label=`Chirp · ${phase}`;
    }
    c.fillStyle='#72cfce';c.fillRect(0,h-5,w*progress,5);
  }
  $('stimulusLabel').textContent=label;$('stimulusSource').textContent='Esquema por eventos · fotogramas originales no disponibles';
}
function rebuildConditions(){stop();const preferred=$('condition').value;
  const baseGraphs=DATA.graphs.filter(g=>g.reg===$('reg').value&&g.protocol===$('protocol').value);
  const conditions=baseGraphs.flatMap(g=>[g.condition,...Object.keys(g.chirp_conditions||{})]);
  options($('condition'),conditions.map(c=>[c,conditionName(c)]),preferred);
  $('condition').disabled=conditions.length===1;
  $('unitList').replaceChildren(...nodes().map(n=>{const o=document.createElement('option');o.value=n.id;return o;}));
  if(!nodes().some(n=>n.id===$('unit').value))$('unit').value='';
  setMethods();
}
function setMethods(){stop();
  const phase=isChirpCondition();
  if(DATA.config.temporal_final_matches_global&&$('view').value==='static'&&previousView!=='static'){
    if(phase)chirpGlobalMethod='residual_BY';else globalMethod='residual_BY';
  }
  previousView=$('view').value;
  const phaseMethods=DATA.config.chirp_condition_methods??['residual_BH','residual_BY'];
  const preferred=isTemporal()?(isPhaseView()?'residual_local_BH':'residual_acumulado_BY'):phase?chirpGlobalMethod:globalMethod;
  const available=isTemporal()?[[preferred,METHOD_NAMES[preferred]]]:phase?phaseMethods.map(key=>[key,METHOD_NAMES[key]]):['residual_BY','correlacion_cruzada'].map(key=>[key,METHOD_NAMES[key]]);
  options($('method'),available,preferred);renderGraph();
}
function renderGraph(){stop();hover=[];matrixHover=null;graph=selectedGraph();configureLayout();
  if(stimulusVideoUrl&&stimulusVideoKey!==stimulusKey())clearStimulusVideo();
  if(!stimulusVideoUrl)$('stimulusOffset').value=(temporalFrames()[0]?.start??graph.analysis_intervals[0][0]).toFixed(5);
  const sample=DATA.samples[$('reg').value];$('sampleBadge').textContent=`${sample.sexo} · ${sample.genotipo} · ${sample.edad_meses===null||sample.edad_meses===undefined?'Edad sin dato':sample.edad_meses+' meses'} · ${nodes().length} unidades`;
  const temporal=isTemporal(),m=$('method').value,frames=temporalFrames(),correction=correctionName();
  $('timeline').hidden=!temporal;$('frame').max=Math.max(0,frames.length-1);$('frame').value=0;
  $('play').disabled=timelinePoints().length<2;$('frame').disabled=!frames.length;$('reset').disabled=!frames.length;
  $('graphTitle').textContent=`${PROTOCOL_NAMES[$('protocol').value]} · ${conditionName(graph.condition)}`;
  $('graphMode').textContent=temporal?`${isSegment()?'Por evento':'Acumulativo'} · ${correction}`:`${correction} · población completa`;
  $('scopeNote').textContent=`Población completa: ${nodes().length} células, con los mismos IDs, orden y coordenadas de Python. ${isChirpCondition()?'Sólo se incluyen las repeticiones de '+conditionName(graph.condition)+'. ':''}${temporal?(isPhaseView()?'Cada red se calcula para esta aparición de fase. Si dura menos de 6 s, incorpora fases cronológicamente vecinas completas. La media residual usa hasta dos repeticiones anteriores y dos posteriores del mismo tipo, excluyendo todos los eventos analizados; puede consultar datos posteriores.':'Pearson residual de las fases completadas hasta el corte: la media por fase y bin se recalcula con las repeticiones de ese prefijo. El ajuste BY considera todos los cortes del registro.'):''}`;
  $('methodNote').textContent=temporal?
    (isPhaseView()?'Pearson residual local a retardo cero: resta la media de repeticiones vecinas de la misma fase, calculada fuera de la ventana analizada. BH a q ≤ 0,05 se aplica como análisis de sensibilidad entre todos los pares y apariciones. BH supone independencia o dependencia positiva adecuada, no verificadas en estos datos.':'Pearson residual acumulado a retardo cero: resta la media por fase y bin entre las repeticiones incorporadas. BY a q ≤ 0,05 ajusta todos los pares y prefijos.')+' El efecto mostrado es r; el p contrasta la covarianza residual mediante intercambios condicionados en ventanas de 40 ms, con cotas conservadoras válidas. Bins de 20 ms. El nulo supone intercambios independientes y equiprobables, dados los conteos de cada ventana y la otra neurona. Es un análisis retrospectivo; las aristas indican asociación, sin demostrar causalidad.':
    isChirpCondition()?`Pearson residual de ${conditionName(graph.condition)}: retira la media por neurona y tiempo relativo de esta fase y reúne sus ${graph.reference.trials} repeticiones, con ${graph.exposure.toFixed(2)} s de exposición. El promedio usa únicamente las ventanas de este tipo. El shuffle exacto y ${correction} se calculan entre sus ${currentSelection().family_size.toLocaleString('es-CL')} parejas, sin p de otros tipos o protocolos.`:m==='residual_BY'?'Pearson residual: asociación simétrica. El color representa su signo; las aristas no llevan flecha.':
    'Aristas BY originales. El color muestra r en el retardo elegido por la prueba original; la flecha sigue el signo del retardo. En 0 ms no hay flecha.';
  if(!temporal&&isChirpCondition()&&correction==='BH')$('methodNote').textContent+=' BH se ofrece como análisis de sensibilidad; su control de FDR supone independencia o dependencia positiva adecuada. BY queda disponible para comparar.';
  if(!temporal&&DATA.config.static_test==='conditional_prefix_residual_covariance'){
    $('methodNote').textContent=m==='correlacion_cruzada'?'Correlación cruzada entre ±100 ms: contraste binomial condicional exacto en ventanas de 40 ms; Bonferroni para 11 retardos y BY entre los pares de esta preparación y condición. La dirección del retardo no demuestra causalidad.':`Pearson residual a retardo cero: media por fase y bin relativo entre las repeticiones de esta condición. El p contrasta la covarianza residual con una cota conservadora de Hoeffding bajo intercambios independientes y equiprobables en ventanas de 40 ms. ${correction} ajusta todos los pares de esta preparación y condición a q ≤ 0,05. Bins de 20 ms. Sin repeticiones, el residual no es estimable.`;
    if(correction==='BH')$('methodNote').textContent+=' BH es un análisis de sensibilidad bajo independencia o dependencia positiva adecuada, no verificadas.';
    if(m==='residual_BY'&&DATA.config.temporal_final_matches_global)$('methodNote').textContent='Resultado global de Pearson residual: es exactamente el último corte de Temporal acumulado, con las mismas aristas, r, p y q. Ambos usan la misma actividad y media por fase/bin y el mismo contraste condicional conservador. BY a q ≤ 0,05 ajusta conjuntamente todos los pares y prefijos de esta preparación y condición. Los cortes anteriores usan menos datos y pueden diferir.';
  }
  if(isMatrix()){
    $('graphTitle').textContent=`Matriz residual · ${PROTOCOL_NAMES[$('protocol').value]} · ${conditionName(graph.condition)}`;
    $('scopeNote').textContent=`${nodes().length} neuronas en el orden original de los datos. Cada fila y columna representa una neurona; consulta sus IDs con el cursor. Se utilizan sólo las ${graph.reference.trials} repeticiones de ${conditionName(graph.condition)}.`;
    $('methodNote').textContent='Matriz descriptiva de Pearson residual: muestra todas las correlaciones estimables tras restar la respuesta media de este tipo de estímulo, sin filtrar por BH o BY. El color usa la misma escala fija de −1 a +1 en todas las preparaciones. Esta vista no prueba significancia ni convierte cada celda en una conexión confirmada.';
  }
  renderFrame();renderCategories();
}
function renderFrame(preserveClock=false){
  if(isMatrix()){renderEdgeTypeMetrics();renderLiteratureMetrics();renderMatrixMetrics();draw();renderPlaybackClock();return;}
  const f=currentFrame(),frames=temporalFrames(),correction=correctionName(),selection=currentSelection(),diagnostics=currentDiagnostics();
  if(!preserveClock)playbackTime=f?(isSegment()?f.start:f.end):null;
  const current=edges(),temporal=isTemporal(),nn=nodes(),located=nn.filter(n=>n.x!==null).length;
  $('play').disabled=timelinePoints().length<2||temporalPending();
  const count=current?.length??null,evaluated=evaluatedCount(),possible=evaluated*(evaluated-1)/2;
  const local=current?.filter(e=>nn[e[0]].x!==null&&nn[e[1]].x!==null).length;
  $('graphMetrics').replaceChildren();
  const values=[['Aristas',count===null?(calculationPending()?'Pendiente':'No estimable'):count],['Densidad',count===null?'—':`${(count/possible*100).toFixed(4)}%`],['Coordenadas',`${located}/${nn.length}`],['Aristas localizables',count===null?'—':`${local}/${count}`]];
  for(const [label,value] of values){const div=text('div','','metric');div.append(text('strong',value),text('span',label));$('graphMetrics').append(div);}
  $('graphStatus').hidden=!calculationPending()&&count!==0&&current!==null;
  $('graphStatus').textContent=calculationPending()?(isChirpCondition()?`El análisis ${isTemporal()?'temporal ':''}de ${conditionName(graph.condition)} está pendiente de cálculo. Ejecuta el generador y vuelve a abrir este HTML.`:'Las animaciones por eventos están pendientes de cálculo. Ejecuta el generador y vuelve a abrir este HTML. Los resultados globales siguen disponibles.'):current===null?(f?.reasons?.[$('method').value]??'No estimable para esta selección.'):count===0?`Sin aristas seleccionadas con ${methodName()} para esta preparación y condición. Ningún par supera el filtro estadístico.`:'';
  if(!temporal&&isChirpCondition())$('graphMode').textContent=calculationPending()?'Pendiente de cálculo':`Residual de la fase · ${correction}`;
  if(count===0&&!isTemporal()&&isChirpCondition()){
    const diagnostic=residualWindowDiagnostic();
    if(diagnostic&&Number.isSafeInteger(diagnostic.combinations))$('graphStatus').textContent+=` El ${diagnostic.full?'shuffle de todas las repeticiones':'shuffle por bloques de cinco'} permite ${diagnostic.combinations.toLocaleString('es-CL')} combinaciones: p bilateral mínimo teórico ${diagnostic.minimumP.toExponential(3)}. ${correction} considera ${diagnostic.familyTests.toLocaleString('es-CL')} pares. La resolución de la prueba puede impedir detectar aristas; este resultado no demuestra que las correlaciones sean cero.`;
    if(!isTemporal()&&Number.isFinite(diagnostics?.p_min))$('graphStatus').textContent+=` Menor p observado antes de ${correction}: ${diagnostics.p_min.toExponential(3)}.`;
    if(!isTemporal()&&Number.isFinite(diagnostics?.q_min))$('graphStatus').textContent+=` Hay ${diagnostics.nominal_pairs_005.toLocaleString('es-CL')} pares con p < 0,05 antes del ajuste; el menor q ${correction} es ${diagnostics.q_min.toLocaleString('es-CL',{minimumFractionDigits:3,maximumFractionDigits:3})}, frente al umbral ${selection.alpha.toLocaleString('es-CL')}.`;
  }
  if(temporal){
    const final=+$('frame').value===frames.length-1;
    $('graphMode').textContent=temporalPending()?'Pendiente de cálculo':`${isPhaseView()?'Por fase':final?'Acumulado final':'Acumulado'} · ${correction}`;
    $('frameNote').textContent=!f?'Se requiere generar esta vista temporal.':`Fase ${+$('frame').value+1}/${frames.length}: ${f.segment.label} · Estímulo: ${f.segment.start.toFixed(2)}–${f.segment.end.toFixed(2)} s. `+(isPhaseView()?`Red local calculada desde cero con ${f.reference.support_indices.length} ${f.reference.support_indices.length===1?'fase':'fases vecinas'}, incluyendo la actual: ${f.reference.analysis_intervals.map(([a,b])=>a.toFixed(2)+'–'+b.toFixed(2)+' s').join('; ')}. Exposición ${f.exposure.toFixed(2)} s. Las referencias para la media quedan fuera de estos intervalos; no se acumulan las redes anteriores.`:`Datos acumulados: ${f.start.toFixed(2)}–${f.end.toFixed(2)} s, con ${f.exposure.toFixed(2)} s de exposición. Se excluyen huecos y se mantienen las fronteras originales. `+(DATA.config.temporal_final_matches_global?'El último corte coincide exactamente con Resultado global → Pearson residual · BY; los cortes anteriores pueden cambiar al incorporar nuevas fases.':'El último corte usa toda la exposición; su contraste y corrección pueden diferir del global.'))+` ${correction} ajusta ${selection.family_size.toLocaleString('es-CL')} hipótesis de esta vista a q ≤ ${selection.alpha.toLocaleString('es-CL')}.`;
    if(f&&isPhaseView())$('frameNote').textContent+=` Referencia con BY: ${f.by_reference_count??0} aristas; con BH: ${count??'no estimable'}. Los cortes pueden compartir datos y referencias.`;
    if(count===0)$('graphStatus').textContent+=' La ausencia de aristas significativas no demuestra ausencia de asociación; no se impone un número mínimo de conexiones.';
  }
  renderEdgeTypeMetrics();renderLiteratureMetrics();draw();renderPlaybackClock();
}
function networkTopology(nn,current){
  if(current===null)return null;
  const cached=topologyCache.get(current);if(cached?.population===nn&&cached.adj.length===nn.length)return cached;
  const n=nn.length,adj=Array.from({length:n},()=>new Set());
  for(const [a,b] of current)if(a!==b){adj[a].add(b);adj[b].add(a);}
  const degree=adj.map(a=>a.size),mean=degree.reduce((a,b)=>a+b,0)/n;
  let inverse=0,largest=n?1:0,clustering=0,closed=0,triples=0;
  for(let source=0;source<n;source++){
    const neighbors=[...adj[source]],k=neighbors.length;
    if(k){
      const distance=new Int32Array(n).fill(-1),queue=[source];distance[source]=0;
      for(let q=0;q<queue.length;q++)for(const next of adj[queue[q]])if(distance[next]<0){distance[next]=distance[queue[q]]+1;inverse+=1/distance[next];queue.push(next);}
      largest=Math.max(largest,queue.length);
    }
    let triangles=0;
    for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)if(adj[neighbors[a]].has(neighbors[b]))triangles++;
    if(k>1)clustering+=2*triangles/(k*(k-1));
    closed+=2*triangles;triples+=k*(k-1);
  }
  const result={adj,population:nn,efficiency:n>1?inverse/(n*(n-1)):null,clustering:n?clustering/n:null,
    transitivity:triples?closed/triples:0,largest:n?largest/n:null,
    degreeCV:mean?Math.sqrt(Math.max(0,degree.reduce((s,k)=>s+(k-mean)**2,0)/n))/mean:null};
  topologyCache.set(current,result);return result;
}
function cellularMixing(nn,adj,index){
  const types=CELL_TYPES[index],cc=nn.map(n=>Number.isFinite(n[index])&&n.chirp_available?types.indexOf(category(n[index],index,true)):-1);
  const mixing=Array.from({length:3},()=>[0,0,0]);let participation=0,valid=0;
  for(let i=0;i<nn.length;i++)if(cc[i]>=0){
    valid++;const counts=[0,0,0];
    for(const j of adj[i])if(cc[j]>=0){counts[cc[j]]++;mixing[cc[i]][cc[j]]++;}
    const k=counts.reduce((a,b)=>a+b,0);if(k)participation+=1-counts.reduce((s,v)=>s+(v/k)**2,0);
  }
  const total=mixing.flat().reduce((a,b)=>a+b,0),marginal=mixing.map(row=>row.reduce((a,b)=>a+b,0));
  const expected=total?marginal.reduce((s,v)=>s+(v/total)**2,0):1;
  return {assortativity:total&&expected<1-1e-12?(mixing.reduce((s,row,k)=>s+row[k],0)/total-expected)/(1-expected):null,
    participation:valid?participation/valid:null};
}
function renderLiteratureMetrics(){
  $('literatureMetrics').hidden=isMatrix();if(isMatrix())return;
  const topology=networkTopology(nodes(),edges()),index=$('colorIndex').value;
  const mixing=topology?cellularMixing(nodes(),topology.adj,index):null;
  const rows=[['Eficiencia global',topology?.efficiency],['Clustering medio',topology?.clustering],
    ['Transitividad',topology?.transitivity],['Fracción en componente mayor',topology?.largest],
    ['CV del grado',topology?.degreeCV],[`Asortatividad · ${index}`,mixing?.assortativity],
    [`Participación entre tipos · ${index}`,mixing?.participation]];
  $('literatureRows').replaceChildren(...rows.map(([label,value])=>{const row=document.createElement('tr');row.append(text('td',label),text('td',value===null||value===undefined?'—':fmt(value,6)));return row;}));
}
function category(value,key,available=true){if(!available)return 'Sin datos de chirp';if(value===null||value===undefined)return 'Sin respuesta';const [low,high]=cuts[key];
  return key==='PI'?(value<low?'OFF':value>high?'ON':'ON–OFF'):(value<low?'Sostenida':value>high?'Transiente':'Intermedia');}
function edgeTypeDensities(){
  const index=$('colorIndex').value,types=CELL_TYPES[index],nn=nodes();
  const classes=nn.map(n=>Number.isFinite(n[index])?types.indexOf(category(n[index],index,n.chirp_available)):-1);
  const counts=types.map((_,k)=>classes.filter(c=>c===k).length),current=edges();
  const rows=[],pairs=new Map();
  for(let a=0;a<types.length;a++)for(let b=a;b<types.length;b++){
    const row={type_i:types[a],type_j:types[b],nodes_i:counts[a],nodes_j:counts[b],
      possible:a===b?counts[a]*(counts[a]-1)/2:counts[a]*counts[b],edges:current===null?null:0,density:null};
    rows.push(row);pairs.set(`${a},${b}`,row);
  }
  let excludedEdges=current===null?null:0;const seen=new Set();
  for(const [i,j] of current??[]){
    if(i===j)continue;
    const pair=i<j?`${i},${j}`:`${j},${i}`;if(seen.has(pair))continue;seen.add(pair);
    const a=classes[i],b=classes[j];
    if(a<0||b<0){excludedEdges++;continue;}
    pairs.get(a<=b?`${a},${b}`:`${b},${a}`).edges++;
  }
  for(const row of rows)if(current!==null&&row.possible>0)row.density=row.edges/row.possible;
  return {index,cutoffs:[...cuts[index]],status:current===null?(calculationPending()?'pending':'not_estimable'):'ready',
    normalization:'selected_unique_neuron_pairs_over_possible_pairs_of_each_type',
    counts:Object.fromEntries(types.map((type,k)=>[type,counts[k]])),
    excluded_nodes:classes.filter(c=>c<0).length,excluded_edges:excludedEdges,rows};
}
function renderEdgeTypeMetrics(){
  $('edgeTypeMetrics').hidden=isMatrix();if(isMatrix())return;
  const data=edgeTypeDensities();
  $('edgeTypeSummary').textContent=`Densidad de aristas por tipo celular · ${INDEX_NAMES[data.index]}`;
  $('edgeTypeCounts').textContent=Object.entries(data.counts).map(([type,n])=>`${type}: ${n} células`).join(' · ');
  $('edgeTypeRows').replaceChildren();
  for(const row of data.rows){
    const tr=text('tr','');
    const density=row.density===null?'—':`${(100*row.density).toLocaleString('es-CL',{minimumFractionDigits:4,maximumFractionDigits:4})}%`;
    for(const value of [`${row.type_i} ↔ ${row.type_j}`,row.edges??'—',row.possible,density])tr.append(text('td',value));
    $('edgeTypeRows').append(tr);
  }
  const state=data.status==='pending'?'Red pendiente de cálculo. ':data.status==='not_estimable'?'Aristas no estimables para este corte. ':'';
  $('edgeTypeNote').textContent=state+'Densidad = aristas seleccionadas / parejas posibles de ese tipo. Dentro de un tipo: n(n−1)/2; entre tipos: nᵢnⱼ. Cada pareja se cuenta una vez, aunque tenga flecha. «—» indica falta de parejas posibles o de una red estimable. '+
    `Sin clasificación válida en este índice: ${data.excluded_nodes} células y ${data.excluded_edges??'—'} aristas excluidas de este desglose. Resumen descriptivo con los cortes celulares actuales.`;
  $('exportEdgeTypes').disabled=data.status!=='ready';
}
function color(value,key=$('colorIndex').value){if(value===null||value===undefined)return '#9caab4';
  const [lo,hi]=cuts[key],v=$('colorMode').value==='categories'?(value<lo?-1:value>hi?1:0):Math.max(-1,Math.min(1,value));
  const end=v<0?[187,90,73]:[57,119,165],mid=[219,226,231],t=Math.abs(v);
  return `rgb(${mid.map((v,i)=>Math.round(v*(1-t)+end[i]*t)).join(',')})`;
}
function electrodePositions(){const nn=nodes();
  const {x_min:minX,x_max:maxX,y_min:minY,y_max:maxY}=DATA.config.board;
  const scale=Math.min(760/(maxX-minX),500/(maxY-minY))*($('layout').value==='orbital'?ORBIT_STYLE.spacingScale:1),cx=(minX+maxX)/2,cy=(minY+maxY)/2;
  return nn.map(n=>n.x===null||n.y===null?null:[450+(n.x-cx)*scale,305-(n.y-cy)*scale]);
}
function positionGroups(points){const groups=new Map();
  points.forEach((p,i)=>{if(p){const k=p.join(',');if(!groups.has(k))groups.set(k,{p,ids:[]});groups.get(k).ids.push(i);}});
  return groups;
}
function positions(){const nn=nodes();if($('layout').value==='circular')return nn.map((n,i)=>[450+250*Math.cos(2*Math.PI*i/nn.length-Math.PI/2),310+250*Math.sin(2*Math.PI*i/nn.length-Math.PI/2)]);
  const centers=electrodePositions();if($('layout').value!=='orbital')return centers;
  const points=centers.map(()=>null);
  // El centro conserva la coordenada medida. La órbita separa las unidades
  // esquemáticamente, en el orden original de la matriz, sin mover electrodos.
  for(const {p,ids} of positionGroups(centers).values())ids.forEach((i,k)=>{
    const angle=2*Math.PI*k/ids.length-Math.PI/2;
    points[i]=[p[0]+ORBIT_STYLE.radius*Math.cos(angle),p[1]+ORBIT_STYLE.radius*Math.sin(angle)];
  });
  return points;
}
// Como en Python: área proporcional a n^0,6; radio proporcional a n^0,3.
function markerRadius(count){return 4*Math.pow(count,.3);}
function nodesAtPointer(px,py){
  const points=positions();let nearest=-1,distance=Infinity;
  points.forEach((p,i)=>{if(p){const d=Math.hypot(p[0]-px,p[1]-py);if(d<distance){nearest=i;distance=d;}}});
  if(nearest<0)return [];
  const p=points[nearest],ids=points.flatMap((q,i)=>q&&q[0]===p[0]&&q[1]===p[1]?[i]:[]);
  return distance<=($('layout').value==='orbital'?ORBIT_STYLE.neuronRadius:markerRadius(ids.length))+4?ids:[];
}
function renderHoverLabel(points,nn){
  const label=$('nodeTooltip');label.hidden=!hover.length;
  if(!hover.length)return;
  label.textContent=hover.map(i=>nn[i].id).join(', ');
  const p=points[hover[0]],x=p[0]*canvas.clientWidth/900,y=p[1]*canvas.clientHeight/640;
  label.style.left=`${Math.max(8,Math.min(x+12,canvas.clientWidth-label.offsetWidth-8))}px`;
  label.style.top=`${Math.max(8,Math.min(y-label.offsetHeight-12,canvas.clientHeight-label.offsetHeight-8))}px`;
}
function renderNodeLegend(){
  const spatial=$('layout').value==='spatial',orbital=$('layout').value==='orbital',counts=new Map();
  for(const n of nodes())if(n.x!==null){const k=`${n.x},${n.y}`;counts.set(k,(counts.get(k)||0)+1);}
  const maximum=Math.max(1,...counts.values()),refs=spatial?[...new Set([1,Math.min(2,maximum),Math.min(4,maximum),maximum])].sort((a,b)=>a-b):[1];
  $('nodeLegend').replaceChildren(text('span',spatial?'Unidades por electrodo:':'Una neurona por nodo:'));
  if(orbital){
    const item=text('span','','node-key'),dot=text('i','','node-dot');dot.style.background='#000';dot.style.border='0';dot.style.width=dot.style.height=`${2*ORBIT_STYLE.electrodeRadius}px`;item.append(dot,text('span','Electrodo (referencia espacial)'));$('nodeLegend').append(item);
  }
  for(const count of refs){const item=text('span','','node-key'),dot=text('i','','node-dot');dot.style.width=dot.style.height=`${2*(orbital?ORBIT_STYLE.neuronRadius:markerRadius(count))}px`;item.append(dot,text('span',orbital?'Neurona':count));$('nodeLegend').append(item);}
  $('nodeColorNote').textContent=spatial?'El gradiente muestra el índice elegido. Los sectores distinguen células que comparten electrodo.':'El color de cada célula muestra el índice elegido.';
  const missing=nodes().filter(n=>n.x===null||n.y===null).length;
  $('layoutNote').textContent=orbital?'Cada punto negro pequeño es un electrodo en su coordenada original. Las neuronas asociadas se distribuyen en una órbita fija: cada una es un nodo y recibe sus propias conexiones. La órbita es esquemática y no indica la posición física de la neurona.'+(missing?` Hay ${missing} unidades sin coordenadas; puedes consultarlas en la vista circular.`:''):spatial?'Un punto por electrodo, como en Python. El área es proporcional a n^0,6, donde n es el número de unidades. Las coordenadas originales se conservan.':'Cada nodo es una célula. La distribución circular es esquemática y no representa distancias físicas.';
  $('internalNote').textContent=spatial?'Las conexiones entre células que comparten un punto se ocultan como trazos. Activa esta opción para marcar sus contornos. Las conexiones se conservan en la exportación y en los cálculos.':'Las conexiones entre neuronas del mismo electrodo también se dibujan. Activa esta opción para marcar en verde el contorno de las neuronas implicadas.';
}
function matrixRGB(value){const t=Math.min(1,Math.abs(value)),end=value<0?[187,90,73]:[57,119,165];return end.map(v=>Math.round(255*(1-t)+v*t));}
function residualMatrixRaster(){
  const matrix=graph.residual_matrix;if(matrixRasters.has(matrix))return matrixRasters.get(matrix);
  const n=nodes().length,raster=document.createElement('canvas');raster.width=raster.height=n;
  const painter=raster.getContext('2d'),pixels=painter.createImageData(n,n);
  let pairs=0,minimum=Infinity,maximum=-Infinity;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    const estimable=matrixPairEstimable(i,j),value=matrix.values[i][j],rgb=estimable?matrixRGB(value):[185,194,201],offset=(i*n+j)*4;
    pixels.data.set([...rgb,255],offset);
    if(i<j&&estimable){pairs++;minimum=Math.min(minimum,value);maximum=Math.max(maximum,value);}
  }
  painter.putImageData(pixels,0,0);
  const result={raster,pairs,minimum:pairs?minimum:null,maximum:pairs?maximum:null};matrixRasters.set(matrix,result);return result;
}
function renderMatrixMetrics(){
  const summary=residualMatrixRaster(),estimable=graph.residual_matrix.estimable.filter(Boolean).length;
  $('graphMode').textContent='Descriptiva · sin selección estadística';$('graphMetrics').replaceChildren();
  const values=[['Neuronas estimables',`${estimable}/${nodes().length}`],['Pares estimables',summary.pairs.toLocaleString('es-CL')],['Rango de r',summary.pairs?`${fmt(summary.minimum)} a ${fmt(summary.maximum)}`:'—'],['Repeticiones',graph.reference.trials]];
  for(const [label,value] of values){const div=text('div','','metric');div.append(text('strong',value),text('span',label));$('graphMetrics').append(div);}
  $('graphStatus').hidden=false;$('graphStatus').textContent='Vista descriptiva sin selección de aristas. Incluye pares que no superan BH o BY; su presencia no demuestra significancia. La diagonal representa la autocorrelación de cada neurona y se excluye del CSV de pares.';
}
function matrixCellAtPointer(px,py){const {left,top,size}=MATRIX_STYLE,n=nodes().length;if(px<left||py<top||px>=left+size||py>=top+size)return null;return [Math.floor((py-top)*n/size),Math.floor((px-left)*n/size)];}
function matrixCellDescription(i,j){const nn=nodes(),prefix=`${nn[i].id} × ${nn[j].id}`;return matrixPairEstimable(i,j)?`${prefix} · r residual: ${fmt(graph.residual_matrix.values[i][j],6)}${i===j?' · diagonal (autocorrelación)':''} · descriptivo, sin prueba de significancia`:`${prefix} · No estimable: al menos una neurona no tiene variación residual suficiente.`;}
function drawResidualMatrix(){
  const {left,top,size}=MATRIX_STYLE,nn=nodes(),n=nn.length,ratio=Math.max(1,canvas.getBoundingClientRect().width/900)*(window.devicePixelRatio||1),width=Math.round(900*ratio),height=Math.round(640*ratio);
  if(canvas.width!==width||canvas.height!==height){canvas.width=width;canvas.height=height;}
  ctx.setTransform(width/900,0,0,height/640,0,0);ctx.clearRect(0,0,900,640);ctx.globalAlpha=1;ctx.imageSmoothingEnabled=false;
  ctx.drawImage(residualMatrixRaster().raster,left,top,size,size);ctx.strokeStyle='#526879';ctx.lineWidth=1;ctx.strokeRect(left,top,size,size);
  ctx.fillStyle='#344f64';ctx.font='13px system-ui';ctx.textAlign='center';
  const ticks=[...new Set(Array.from({length:Math.min(6,n)},(_,k)=>Math.round(k*(n-1)/Math.max(1,Math.min(6,n)-1))))];
  for(const index of ticks){const position=(index+.5)*size/n;ctx.fillText(index+1,left+position,top-10);ctx.fillText(index+1,left-20,top+position+4);}
  ctx.fillText('Neuronas · orden original',left+size/2,top+size+27);
  ctx.textAlign='left';ctx.fillText('r residual',650,top+5);
  for(let k=0;k<100;k++){ctx.fillStyle=`rgb(${matrixRGB(1-2*k/99).join(',')})`;ctx.fillRect(650,top+20+k*2,22,2.1);}
  ctx.fillStyle='#344f64';ctx.fillText('+1',682,top+27);ctx.fillText('0',682,top+124);ctx.fillText('−1',682,top+220);
  ctx.fillStyle=MATRIX_STYLE.missing;ctx.fillRect(650,top+246,18,18);ctx.fillStyle='#344f64';ctx.fillText('No estimable',680,top+260);
  ctx.fillText('Todas las repeticiones',650,top+302);ctx.fillText('Sin filtro BH / BY',650,top+326);
  const selected=nn.findIndex(node=>node.id===$('unit').value.trim());
  if(selected>=0){const cell=size/n;ctx.strokeStyle='#00677e';ctx.lineWidth=1.5;ctx.strokeRect(left,top+selected*cell,size,cell);ctx.strokeRect(left+selected*cell,top,cell,size);}
  const tooltip=$('nodeTooltip');tooltip.hidden=!matrixHover;
  if(matrixHover){
    const [i,j]=matrixHover,cell=size/n,x=left+(j+.5)*cell,y=top+(i+.5)*cell;ctx.strokeStyle='#111';ctx.lineWidth=1.5;ctx.strokeRect(left+j*cell,top+i*cell,cell,cell);
    tooltip.textContent=matrixCellDescription(i,j);tooltip.style.left=`${Math.max(8,Math.min((x+12)*canvas.clientWidth/900,canvas.clientWidth-tooltip.offsetWidth-8))}px`;tooltip.style.top=`${Math.max(8,Math.min((y-12)*canvas.clientHeight/640-tooltip.offsetHeight,canvas.clientHeight-tooltip.offsetHeight-8))}px`;
  }
  $('hoverInfo').textContent=matrixHover?matrixCellDescription(...matrixHover):'Pasa el cursor sobre una celda para consultar las dos neuronas y su r residual. Busca una unidad para resaltar su fila y columna.';
  $('nodeLegend').replaceChildren(text('span','Color de la celda: Pearson residual · rojo negativo · blanco cero · azul positivo · gris no estimable.'));
  $('nodeColorNote').textContent='La matriz usa r residual. Los índices celulares y sus cortes no modifican sus colores.';
  $('layoutNote').textContent='Filas y columnas conservan el orden original de las neuronas. Escala fija −1 a +1 para comparar preparaciones. La matriz utiliza todas las repeticiones de este tipo de estímulo y no filtra por significancia.';
  $('internalNote').textContent='Las posiciones de filas y columnas identifican neuronas; no representan distancias físicas.';
  canvas.setAttribute('aria-label',`Matriz descriptiva de Pearson residual, ${n} neuronas, sin selección estadística. Escala fija de −1 a +1; gris indica no estimable. Consulta los IDs y r con el cursor o exporta todos los pares estimables en CSV.`);
}
function draw(){
  if(isMatrix()){drawResidualMatrix();return;}
  const nn=nodes(),orbital=$('layout').value==='orbital',centers=orbital?electrodePositions():null,points=positions(),current=edges(),selection=nn.map((n,i)=>n.id===$('unit').value.trim()?i:-1).filter(i=>i>=0),selected=selection.length?selection:hover,key=$('colorIndex').value;
  const ratio=Math.max(1,canvas.getBoundingClientRect().width/900)*(window.devicePixelRatio||1),width=Math.round(900*ratio),height=Math.round(640*ratio);
  if(canvas.width!==width||canvas.height!==height){canvas.width=width;canvas.height=height;}
  ctx.setTransform(width/900,0,0,height/640,0,0);
  const groups=positionGroups(points),radii=[];
  for(const {ids} of groups.values())for(const i of ids)radii[i]=orbital?ORBIT_STYLE.neuronRadius:markerRadius(ids.length);
  ctx.clearRect(0,0,900,640);ctx.fillStyle='#526879';ctx.font='14px system-ui';
  if($('layout').value!=='circular'){
    ctx.strokeStyle='#dce6ec';ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(45,35);ctx.lineTo(45,585);ctx.lineTo(860,585);ctx.stroke();ctx.fillText(orbital?'Electrodos: coordenadas originales · neuronas: separación esquemática':'x / y: escala original del CSV de electrodos',50,620);
  }else ctx.fillText('Esquema por célula · sin distancia física',50,620);
  if(orbital){
    ctx.strokeStyle='#e4ebef';ctx.lineWidth=.7;
    for(const {p} of positionGroups(centers).values()){ctx.beginPath();ctx.arc(...p,ORBIT_STYLE.radius,0,2*Math.PI);ctx.stroke();}
  }
  const oriented=new Set((current||[]).filter(e=>e[3]).map(e=>`${e[0]},${e[1]}`));
  const visible=[],internalNodes=new Set();
  for(const edge of current||[]){
    const [i,j]=edge,a=points[i],b=points[j];if(!a||!b)continue;
    if(nn[i].x!==null&&nn[i].x===nn[j].x&&nn[i].y===nn[j].y){internalNodes.add(i);internalNodes.add(j);}
    // Una conexión entre células del mismo electrodo queda dentro del marcador.
    // Se indica opcionalmente con el contorno, sin dibujar un bucle.
    if(i===j||(a[0]===b[0]&&a[1]===b[1])){internalNodes.add(i);internalNodes.add(j);}
    else visible.push(edge);
  }
  const highlightedEdges=visible.filter(e=>selected.includes(e[0])||selected.includes(e[1]));
  // Se dibuja toda la red y luego se resaltan las conexiones de la selección.
  // La selección nunca reduce la opacidad de las demás aristas.
  function drawEdge([i,j,w,arrow],highlighted=false){
    const a=points[i],b=points[j];if(!a||!b)return;
    ctx.strokeStyle=w<0?GRAPH_STYLE.negative:GRAPH_STYLE.positive;ctx.fillStyle=ctx.strokeStyle;ctx.globalAlpha=highlighted?1:.78;ctx.lineWidth=highlighted?2.8:1.5;
    const dx=b[0]-a[0],dy=b[1]-a[1],distance=Math.hypot(dx,dy),ux=dx/distance,uy=dy/distance;
    const straight=orbital&&nn[i].x===nn[j].x&&nn[i].y===nn[j].y;
    let offset=!straight&&arrow&&oriented.has(`${j},${i}`)?18:0;
    // Las neuronas del mismo electrodo se conectan con segmentos rectos.
    if(orbital&&!straight&&distance<24&&!offset){const center=centers[i],side=-uy*((a[0]+b[0])/2-center[0])+ux*((a[1]+b[1])/2-center[1]);offset=(side<0?-1:1)*10;}
    const control=[(a[0]+b[0])/2-uy*offset,(a[1]+b[1])/2+ux*offset];
    const startAngle=orbital?Math.atan2(control[1]-a[1],control[0]-a[0]):Math.atan2(dy,dx),endAngle=orbital?Math.atan2(b[1]-control[1],b[0]-control[0]):Math.atan2(dy,dx);
    const endInset=radii[j]+(straight?1:2);
    const start=[a[0]+Math.cos(startAngle)*(radii[i]+1),a[1]+Math.sin(startAngle)*(radii[i]+1)],head=[b[0]-Math.cos(endAngle)*endInset,b[1]-Math.sin(endAngle)*endInset];
    ctx.beginPath();ctx.moveTo(...start);if(straight)ctx.lineTo(...head);else ctx.quadraticCurveTo(...control,...head);const angle=straight?Math.atan2(dy,dx):Math.atan2(head[1]-control[1],head[0]-control[0]);
    const arrowSize=straight?Math.min(8,Math.hypot(head[0]-start[0],head[1]-start[1])/3):orbital?Math.min(8,(Math.hypot(control[0]-start[0],control[1]-start[1])+Math.hypot(head[0]-control[0],head[1]-control[1]))/3):8;
    ctx.stroke();if(arrow){ctx.beginPath();ctx.moveTo(...head);ctx.lineTo(head[0]-arrowSize*Math.cos(angle-.4),head[1]-arrowSize*Math.sin(angle-.4));ctx.lineTo(head[0]-arrowSize*Math.cos(angle+.4),head[1]-arrowSize*Math.sin(angle+.4));ctx.closePath();ctx.fill();}
  }
  visible.forEach(e=>drawEdge(e));highlightedEdges.forEach(e=>drawEdge(e,true));
  ctx.globalAlpha=1;
  if(orbital){ctx.fillStyle='#000';for(const {p} of positionGroups(centers).values()){ctx.beginPath();ctx.arc(...p,ORBIT_STYLE.electrodeRadius,0,2*Math.PI);ctx.fill();}}
  for(const {p,ids} of groups.values()){
    const radius=radii[ids[0]],highlight=ids.some(i=>selected.includes(i)),outline=$('markInternal').checked&&ids.some(i=>internalNodes.has(i))?GRAPH_STYLE.internal:GRAPH_STYLE.outline;
    ids.forEach((i,k)=>{ctx.beginPath();ctx.moveTo(...p);ctx.arc(p[0],p[1],radius,2*Math.PI*k/ids.length-Math.PI/2,2*Math.PI*(k+1)/ids.length-Math.PI/2);ctx.closePath();ctx.fillStyle=color(nn[i][key]);ctx.fill();});
    ctx.beginPath();ctx.arc(...p,radius,0,2*Math.PI);ctx.strokeStyle=outline;ctx.lineWidth=GRAPH_STYLE.outlineWidth;ctx.stroke();
    if(highlight){ctx.beginPath();ctx.arc(...p,radius+3,0,2*Math.PI);ctx.strokeStyle=outline;ctx.lineWidth=2.4;ctx.stroke();}
  }
  if(current===null){ctx.fillStyle='#fff8e9';ctx.fillRect(200,260,500,75);ctx.fillStyle='#71521c';ctx.font='18px system-ui';ctx.textAlign='center';ctx.fillText(calculationPending()?'Análisis pendiente de cálculo':'No estimable para esta selección',450,290);ctx.font='14px system-ui';ctx.fillText(calculationPending()?'Ejecuta el generador para completar esta condición.':currentFrame()?.reasons?.[$('method').value]||graph.reasons?.[$('method').value]||($('method').value.startsWith('residual_')?($('protocol').value==='tablero'?'Residual de tablero: una sola presentación.':'Residual: faltan repeticiones por fase.'):'El intervalo no contiene exposición suficiente.'),450,317,470);ctx.textAlign='left';}
  $('hoverInfo').textContent=hover.length?hover.map(i=>`${nn[i].id} · ${key}: ${fmt(nn[i][key])} · ${category(nn[i][key],key,nn[i].chirp_available)} · ${nn[i].x===null?'sin coordenada':`electrodo ${nn[i].electrode}`}`).join(' | '):current?.length===0?'Sin aristas seleccionadas para este método y condición.':'Pasa el mouse sobre un nodo para ver su nombre. Selecciona una célula para resaltar sus conexiones.';
  renderHoverLabel(points,nn);
  renderNodeLegend();
  canvas.setAttribute('aria-label',`Red ${methodName()}, ${nn.length} células, ${current===null?'aristas no estimables':`${current.length} aristas`}. Consulta los nodos con el mouse y exporta las conexiones en CSV.`);
}
function renderCategories(){const key=$('colorIndex').value,counts=new Map();
  for(const n of nodes()){
    const c=category(n[key],key,n.chirp_available);counts.set(c,(counts.get(c)||0)+1);
  }
  $('categorySummary').textContent=[...counts].map(([label,count])=>`${label}: ${count}`).join(' · ');
  renderEdgeTypeMetrics();renderLiteratureMetrics();
}
function selectNode(id){$('unit').value=id;draw();}
function download(name,data,type='application/json'){const blob=new Blob([data],{type}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1500);}
function csv(rows){if(!rows.length)return '';const keys=[...new Set(rows.flatMap(r=>Object.keys(r)))];const cell=v=>{if(v===null||v===undefined)return '';let s=String(v);if(typeof v==='string'&&/^[=+\-@\t\r]/.test(s))s="'"+s;return '"'+s.replaceAll('"','""')+'"';};return '\uFEFF'+[keys.map(cell).join(','),...rows.map(r=>keys.map(k=>cell(r[k])).join(','))].join('\r\n');}
function session(){
  const frame=currentFrame(),speed=playbackSettings(),matrix=isMatrix();
  return {schema:14,matriz_descriptiva:matrix,escala_correlacion:matrix?[-1,1]:null,significancia_evaluada:!matrix,
    inicio_s:frame?.start??(isChirpCondition()?graph.analysis_intervals[0][0]:null),
    fin_s:frame?.end??(isChirpCondition()?graph.analysis_intervals.at(-1)[1]:null),
    exposicion_s:frame?.exposure??(isChirpCondition()?graph.exposure:null),
    reloj_registro_s:isTemporal()?playbackTime:null,
    modo_reproduccion:speed.mode==='blocks'?'bloques_temporales':'tiempo_registro',
    velocidad_reproduccion:speed.mode==='time'?speed.rate:null,bloques_por_segundo:speed.mode==='blocks'?speed.rate:null,
    preparacion:$('reg').value,experimento:$('protocol').value,condicion:$('condition').value,
    metodo:matrix?'pearson_residual_descriptivo':$('method').value,
    vista:matrix?'matriz_descriptiva':$('view').value,ventana:+$('frame').value,
    modo_temporal:isTemporal()?(isPhaseView()?'por_fase_residual_local':'acumulativo'):null,
    estimacion_temporal:frame?.estimate_id??null,referencia_temporal:frame?.reference??null,
    referencia_residual:!isTemporal()&&isChirpCondition()?graph.reference:null,
    seleccion_estadistica:matrix?{type:'none',correction:'none',inference:false}:currentSelection(),
    tipo_estimulo_chirp:isChirpCondition()?graph.condition:null,segmentacion:DATA.config.temporal_schedule,
    evento:frame?.segment??null,calculos_temporales_pendientes:temporalPending(),calculo_pendiente:calculationPending(),
    mostrar_estimulo:$('showStimulus').checked,estimulo:stimulusVideoUrl?'video_local':'esquema_eventos',
    inicio_video_en_registro_s:Number($('stimulusOffset').value),indice:matrix?null:$('colorIndex').value,
    representacion:matrix?'r_residual':$('colorMode').value,estilo_nodos:matrix?null:'index',
    marcar_conexiones_internas:!matrix&&$('markInternal').checked,unidades_mostradas:nodes().length,
    unidades_evaluadas:evaluatedCount(),poblacion_evaluada:'completa',cortes:structuredClone(cuts),
    cortes_exploratorios:true,densidad_aristas_por_tipo:matrix?null:edgeTypeDensities(),formulas:DATA.config,ubicacion:$('layout').value};
}
function exportEdgeTypeDensities(){
  if(isMatrix())return;
  const data=edgeTypeDensities();if(data.status!=='ready')return;
  const s=session(),rows=data.rows.map(row=>({registro:s.preparacion,experimento:s.experimento,condicion:s.condicion,
    metodo:s.metodo,vista:s.vista,evento:s.evento?.label??null,estimacion:s.estimacion_temporal,
    indice:data.index,corte_inferior:data.cutoffs[0],corte_superior:data.cutoffs[1],tipo_i:row.type_i,tipo_j:row.type_j,
    celulas_i:row.nodes_i,celulas_j:row.nodes_j,aristas:row.edges,parejas_posibles:row.possible,
    densidad:row.density,densidad_porcentaje:row.density===null?null:100*row.density,
    celulas_sin_clasificacion:data.excluded_nodes,aristas_sin_clasificacion:data.excluded_edges,
    correccion:s.seleccion_estadistica?.correction??correctionName(),q:s.seleccion_estadistica?.alpha??null,
    resumen:'descriptivo_parejas_unicas',inicio_s:s.inicio_s,fin_s:s.fin_s}));
  download('densidades_por_tipo_celular.csv',csv(rows),'text/csv;charset=utf-8');
}
function exportEdges(){
  if(isMatrix()){exportResidualMatrix();return;}
  const current=edges();
  if(current===null){$('exportError').textContent=calculationPending()?'Primero ejecuta los cálculos de esta condición.':'Esta selección no es estimable.';return;}
  $('exportError').textContent='';
  const nn=nodes(),s=session(),frame=currentFrame(),reference=s.referencia_temporal??s.referencia_residual,correction=correctionName();
  const selectionLabel=isTemporal()?(isPhaseView()?'BH_conjunto_pares_fases_locales':'BY_conjunto_pares_prefijos'):DATA.config.temporal_final_matches_global&&$('method').value==='residual_BY'?'BY_conjunto_pares_prefijos_global_final':isChirpCondition()?`${correction}_chirp_tipo_estimulo_independiente`:'BY_original';
  const metadata={registro:s.preparacion,experimento:s.experimento,condicion:s.condicion,metodo:s.metodo,vista:s.vista,
    modo_temporal:s.modo_temporal,evento:frame?.segment?.label??null,estimacion:s.estimacion_temporal,
    referencia:reference?.type??null,fase_referencia:reference?.phase??null,repeticiones_referencia:reference?.trials??null,
    intervalos_referencia:reference?JSON.stringify(reference.analysis_intervals):null,
    referencias_media:reference?.mean_references?JSON.stringify(reference.mean_references):null,
    eventos_soporte:reference?.support_indices?.join(';')??null,
    inicio_actividad_s:frame?.segment?.analysis_start??null,fin_actividad_s:frame?.segment?.analysis_end??null,
    poblacion_evaluada:s.poblacion_evaluada,unidades_evaluadas:s.unidades_evaluadas,
    familia_hipotesis:s.seleccion_estadistica?.family_size??null,
    ajuste_retardos:s.seleccion_estadistica?.lag_correction??null,
    ajuste_temporal:s.seleccion_estadistica?.temporal_correction??null,
    contrato_temporal:s.seleccion_estadistica?.contract??null,
    calculo_p:s.seleccion_estadistica?.p_computation??null,efecto:s.seleccion_estadistica?.effect??null,
    bin_s:s.seleccion_estadistica?.bin_s??DATA.config.bin_s,
    ventana_jitter_s:s.seleccion_estadistica?.jitter_s??null,
    retardos_probados_ms:s.seleccion_estadistica?.lags_ms?.join(';')??null,
    seleccion_retrospectiva:s.seleccion_estadistica?.retrospective??null,
    inicio_s:s.inicio_s,fin_s:s.fin_s,exposicion_s:s.exposicion_s,seleccion:selectionLabel};
  const rows=current.map(([i,j,w,arrow,lag,p,q,pKind])=>({...metadata,estado:'arista_significativa',
    unidad_i:nn[i].id,unidad_j:nn[j].id,orientada:arrow,peso:w,p_sin_ajuste:p??null,tipo_p:pKind??null,
    [`q_${correction}`]:q??null,[`umbral_q_${correction}`]:s.seleccion_estadistica?.alpha??null,retardo_ms:lag,
    coordenadas_disponibles:nn[i].x!==null&&nn[j].x!==null}));
  if(!rows.length)rows.push({...metadata,estado:'sin_aristas_significativas',unidad_i:null,unidad_j:null,
    orientada:null,peso:null,p_sin_ajuste:null,tipo_p:null,[`q_${correction}`]:null,
    [`umbral_q_${correction}`]:s.seleccion_estadistica?.alpha??null,retardo_ms:null,coordenadas_disponibles:null});
  download('aristas.csv',csv(rows),'text/csv;charset=utf-8');
}
function exportResidualMatrix(){
  $('exportError').textContent='';const nn=nodes(),s=session(),reference=s.referencia_residual,rows=[];
  for(let i=0;i<nn.length;i++)for(let j=i+1;j<nn.length;j++)if(matrixPairEstimable(i,j))rows.push({
    registro:s.preparacion,experimento:s.experimento,condicion:s.condicion,metodo:s.metodo,vista:s.vista,
    unidad_i:nn[i].id,unidad_j:nn[j].id,r_residual:graph.residual_matrix.values[i][j],
    seleccion:'ninguna_descriptivo',significancia_evaluada:false,
    repeticiones:reference?.trials??null,referencia_residual:reference?.type??null,
    intervalos_analizados:JSON.stringify(reference?.analysis_intervals??graph.analysis_intervals),
    exposicion_s:graph.exposure,bin_s:graph.residual_matrix.bin_s??DATA.config.bin_s??.02});
  const output=rows.length?csv(rows):'registro,experimento,condicion,metodo,vista,unidad_i,unidad_j,r_residual,seleccion,significancia_evaluada,repeticiones,referencia_residual,intervalos_analizados,exposicion_s,bin_s\r\n';
  download('correlaciones_residuales_descriptivas.csv',output,'text/csv;charset=utf-8');
}

options($('reg'),Object.keys(DATA.samples).sort().map(r=>[r,`${r} · ${DATA.samples[r].genotipo} · ${DATA.samples[r].sexo}`]));options($('protocol'),Object.entries(PROTOCOL_NAMES));
$('reg').onchange=rebuildConditions;$('protocol').onchange=rebuildConditions;$('condition').onchange=setMethods;$('method').onchange=()=>{if(!isTemporal()){if(isChirpCondition())chirpGlobalMethod=$('method').value;else globalMethod=$('method').value;}renderGraph();};$('view').onchange=setMethods;
$('frame').oninput=()=>{stop();renderFrame();};$('play').onclick=play;$('reset').onclick=()=>{stop();$('frame').value=0;renderFrame();};
$('speed').onchange=()=>{const playing=timer!==null;stop();if(playing)play();else renderPlaybackClock();};
document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});
$('showStimulus').onchange=()=>renderStimulus();$('stimulusOffset').oninput=()=>renderStimulus();
$('clearStimulusVideo').onclick=()=>{clearStimulusVideo();renderStimulus();};
$('stimulusFile').onchange=()=>{
  const file=$('stimulusFile').files[0];if(!file)return;
  clearStimulusVideo(false);stimulusVideoUrl=URL.createObjectURL(file);stimulusVideoKey=stimulusKey();
  $('stimulusVideo').src=stimulusVideoUrl;$('stimulusFileStatus').textContent=`${file.name} · vídeo local de esta preparación y condición. Ajusta el inicio si es necesario.`;renderStimulus();
};
$('stimulusVideo').onloadedmetadata=()=>renderStimulus();
$('stimulusVideo').onerror=()=>{if(!stimulusVideoUrl)return;clearStimulusVideo();$('stimulusFileStatus').textContent='El navegador no puede leer este vídeo. Prueba otro formato. Se muestra el esquema.';renderStimulus();};
window.addEventListener('pagehide',()=>{stop();if(stimulusVideoUrl)URL.revokeObjectURL(stimulusVideoUrl);});
$('layout').onchange=()=>{const index=$('frame').value,time=playbackTime;renderGraph();if(isTemporal()){$('frame').value=index;renderFrame();playbackTime=time;renderPlaybackClock();}};$('markInternal').onchange=draw;window.addEventListener('resize',()=>{hover=[];draw();});$('unit').oninput=draw;$('clearUnit').onclick=()=>{hover=[];selectNode('');};
canvas.onmousemove=event=>{const box=canvas.getBoundingClientRect(),px=(event.clientX-box.left)*900/box.width,py=(event.clientY-box.top)*640/box.height;if(isMatrix()){matrixHover=matrixCellAtPointer(px,py);hover=[];}else{matrixHover=null;hover=nodesAtPointer(px,py);}draw();};canvas.onmouseleave=()=>{hover=[];matrixHover=null;draw();};
canvas.onclick=event=>{
  const box=canvas.getBoundingClientRect(),px=(event.clientX-box.left)*900/box.width,py=(event.clientY-box.top)*640/box.height;
  if(isMatrix()){matrixHover=matrixCellAtPointer(px,py);hover=[];selectNode(matrixHover?nodes()[matrixHover[0]].id:'');}
  else{matrixHover=null;hover=nodesAtPointer(px,py);selectNode(hover.length?nodes()[hover[0]].id:'');}
};
function refreshColor(){const key=$('colorIndex').value;[$('low').value,$('high').value]=cuts[key];$('legendLeft').textContent=key==='PI'?'OFF · −1':'Sostenida · −1';$('legendRight').textContent=key==='PI'?'ON · +1':'Transiente · +1';$('cutError').textContent='';draw();renderCategories();}
$('colorIndex').onchange=refreshColor;$('colorMode').onchange=()=>{draw();renderCategories();};
for(const id of ['low','high'])$(id).oninput=()=>{const low=Number($('low').value),high=Number($('high').value);if($('low').value===''||$('high').value===''||!Number.isFinite(low)||!Number.isFinite(high)||low< -1||high>1||low>=high){$('cutError').textContent='Usa −1 ≤ corte inferior < corte superior ≤ 1.';return;}$('cutError').textContent='';cuts[$('colorIndex').value]=[low,high];draw();renderCategories();};
$('exportEdges').onclick=exportEdges;$('exportEdgeTypes').onclick=exportEdgeTypeDensities;$('exportSession').onclick=()=>download('configuracion_explorador.json',JSON.stringify(session(),null,2));
if(Object.keys(DATA.samples).length){rebuildConditions();refreshColor();}else{$('methodNote').textContent='Base sin preparaciones cargadas. Inicia el laboratorio local (abrir_laboratorio.sh en Linux/macOS, abrir_laboratorio.bat en Windows o python3 laboratorio.py servir) e importa tus datos en "Importar datos a la base procesada".';}
