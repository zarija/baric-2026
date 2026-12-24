(() => {
  "use strict";
  const $ = id => document.getElementById(id);
  const d = window.BARIC;
  if (!d) {
    $("missing").hidden = false;
    $("viewer").hidden = true;
    return;
  }
  // Decode the local file directly, including on file:// where fetch may fail.
  for (const s of Object.values(d.samples)) {
    const bytes = Uint8Array.from(atob(s.data), ch => ch.charCodeAt(0));
    const view = new DataView(bytes.buffer);
    const Type = s.raw ? Int32Array : Float32Array;
    s.data = Type.from({length: bytes.length / 4}, (_, i) =>
      s.raw ? view.getInt32(i * 4, true) : view.getFloat32(i * 4, true));
  }
  const first = d.start, last = first + d.duration;
  const ink = "#25282c", blue = "#2289e6", orange = "#e87b2e", violet = "#8053ce";
  const amber = "#ac4c08", grid = "#e3e5e8", grey = "#626970";
  const clamp = (x, lo, hi) => Math.max(lo, Math.min(x, hi));
  const clock = (t, full = true) => new Date(Math.round(t)*1000).toISOString().slice(11, full ? 19 : 16);
  const cursorClock = t => new Date(Math.round(t*1000)).toISOString().slice(11,23);
  const number = x => Number(x.toPrecision(3)).toString().replace("-", "−");
  const panels = [$("origin"), $("seismic"), $("pressure")];
  const ground = $("groundTrace"), source = $("airSource"), band = $("airBand");
  const pressure = () => d.samples[source.value + (d.samples[source.value].raw ? "" : band.value)];
  let previous = [ground.value, source.value, band.value];
  // The shared view uses a single clock. Event buttons align the seismic
  // and pressure guides on screen while preserving both local timestamps.
  const events = [...document.querySelectorAll("[data-event]")];
  let lo = first, hi = last, event = null;
  const shift = () => event ? d.late[event]-d.ground[event] : 0;
  const end = () => last-shift();
  let cursor = null, drag = null, pending = false;
  const seismic = () => d.samples[ground.value];
  const nearest = (s,t) => clamp(Math.round((t-s.start)*s.hz),0,s.data.length-1);
  const sample = (s,t) => s.data[nearest(s,t)];
  const minimum = 2;
  const guides = () => $("guides").checked;

  function traceBounds(s, lo, hi) {
    // RMS timestamps mark bin centers. Include only bins with nonzero
    // overlap with [lo, hi), so neighboring peaks cannot set the scale.
    if (s.hz === 1) {
      const edge = s.start - 0.5;
      return [Math.max(0, Math.floor(lo - edge)),
              Math.min(s.data.length - 1, Math.ceil(hi - edge) - 1)];
    }
    // For continuous traces include a sample at either side to draw the
    // line all the way to the boundaries of the plotting area.
    return [Math.max(0, Math.floor((lo - s.start) * s.hz)),
            Math.min(s.data.length - 1, Math.ceil((hi - s.start) * s.hz))];
  }

  function render(canvas, k, lo, hi, offset=0) {
    if (!k && !guides()) return;
    const width = canvas.clientWidth, height = canvas.clientHeight;
    const scale = window.devicePixelRatio || 1;
    canvas.width = Math.round(width*scale);
    canvas.height = Math.round(height*scale);
    const ctx = canvas.getContext("2d");
    ctx.scale(scale,scale);
    const left = width<550 ? 60 : 68, right = width - (width<550 ? 15 : 30);
    const span = hi - lo, top = k && guides() ? 28 : 9, bottom = height-24;
    const X = t => left + (right-left)*(t-lo)/span;
    canvas.seconds = x => lo - offset + clamp((x-left)/(right-left),0,1)*span;
    function line(x,y,x2,y2,color,weight=1,dash=[]) {
      ctx.strokeStyle=color; ctx.lineWidth=weight; ctx.setLineDash(dash);
      ctx.beginPath(); ctx.moveTo(x,y); ctx.lineTo(x2,y2); ctx.stroke();
    }
    function text(x,y,str,color=grey,align="center",bold=false) {
      ctx.font=(bold?"600 12px":"11px")+" -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.fillStyle=color; ctx.textAlign=align;
      ctx.fillText(str,x,y);
    }
    const want = span / Math.max(2,Math.floor((right-left)/85));
    const step = span===d.duration ? (right-left>=460?300:600)
      : [1,2,5,10,15,20,30,60,120,180,300,600,900].find(v=>v>=want)||900;
    const tickStart=span===d.duration ? lo : Math.ceil(lo/step)*step;
    for(let t=tickStart;t<=hi;t+=step) {
      const x=X(t);
      line(x,k?top:bottom,x,bottom+3,k?grid:grey,.8);
      text(clamp(x,32,width-30),height-6,clock(t,step<60));
    }
    if(!k) {
      line(left,bottom,right,bottom,grey);
      if(span===d.duration) {
        for(let t=first;t<=last;t+=60)line(X(t),bottom,X(t),bottom+(t%300===0?5:2),grey,.8);
      }
    } else {
      const s=k===1?seismic():pressure();
      const [a,b]=traceBounds(s, lo, hi);
      const xAt=i=>X(s.start+i/s.hz);
      let min=Infinity,max=-Infinity;
      for(let i=a;i<=b;i++) {min=Math.min(min,s.data[i]);max=Math.max(max,s.data[i]);}
      let Y;
      function tick(value) {
        const y=Y(value);
        line(left,y,right,y,value===0?"#a2adb4":grid,.75);
        text(left-8,y+4,s.raw ? value.toLocaleString("en-US") : number(value),grey,"right");
      }
      if(s.raw) {
        // Scale around the visible instrument baseline without removing it.
        const padding=Math.max(2, Math.ceil((max-min)*.06));
        const low=min-padding, high=max+padding;
        Y=v=>bottom-(v-low)/(high-low)*(bottom-top);
        const target=(high-low)/5;
        const base=10**Math.floor(Math.log10(target));
        const dy=Math.max(1,Math.ceil(base*[1,1.25,2,2.5,4,5,8,10].find(n=>base*n>=target)));
        for(let v=Math.ceil(low/dy)*dy;v<=high;v+=dy)tick(v);
      } else if(s.hz>1) {
        const peak=Math.max(Math.abs(min),Math.abs(max),1e-10);
        const unit=10**Math.floor(Math.log10(peak));
        const limit=Math.ceil(peak*2/unit)*unit/2;
        Y=v=>bottom-(v+limit)/(2*limit)*(bottom-top);
        [-limit,-limit/2,0,limit/2,limit].forEach(tick);
      } else {
        const floor=Math.floor(Math.log10(min)),ceil=Math.max(floor+1,Math.ceil(Math.log10(max)));
        Y=v=>bottom-(Math.log10(v)-floor)/(ceil-floor)*(bottom-top);
        for(let i=floor;i<=ceil;i++)tick(10**i);
      }
      ctx.save(); ctx.beginPath(); ctx.rect(left,top-1,right-left,bottom-top+2); ctx.clip();
      ctx.beginPath(); ctx.strokeStyle=k===1?blue:orange; ctx.lineWidth=span>300 ? .88 : 1.2;ctx.setLineDash([]);
      // At close zoom show each RMS estimate across its full one-second bin.
      if (s.hz===1 && span < (right-left)/4) {
        for (let i=a;i<=b;i++) {
          const y=Y(s.data[i]);
          ctx.lineTo(xAt(i-.5),y);
          ctx.lineTo(xAt(i+.5),y);
        }
      } else for (let i=a;i<=b;) {
        // Draw both extrema in sample order at each screen column when zoomed out.
        const column=Math.floor(xAt(i));
        let low=i,high=i,j=i+1;
        while (j<=b && Math.floor(xAt(j))===column) {
          if(s.data[j]<s.data[low])low=j;
          if(s.data[j]>s.data[high])high=j;
          j++;
        }
        const p=Math.min(low,high),q=Math.max(low,high);
        ctx.lineTo(xAt(p),Y(s.data[p]));
        if(q!==p)ctx.lineTo(xAt(q),Y(s.data[q]));
        i=j;
      }
      ctx.stroke();
      if(s.raw && (right-left)/span/s.hz>6) {
        ctx.fillStyle=k===1?blue:orange;
        for(let i=a;i<=b;i++){
          ctx.beginPath();ctx.arc(xAt(i),Y(s.data[i]),2,0,Math.PI*2);ctx.fill();
        }
      }
      ctx.restore();
      if(guides() && k===1 && ground.value==="divsRms") {
        for(const [e,t] of Object.entries(d.possible)) {
          if(t<lo||t>hi)continue;
          const x=X(t),y=Math.max(top+10,Y(sample(s,t))-4);
          ctx.beginPath();ctx.moveTo(x-4,y-7);ctx.lineTo(x+4,y-7);ctx.lineTo(x,y);ctx.closePath();
          ctx.fillStyle=e==="A"?"white":grey;ctx.fill();ctx.strokeStyle=grey;ctx.stroke();
        }
      }
      if(guides() && d.origin.B>=lo && d.origin.B<=hi)line(X(d.origin.B),top,X(d.origin.B),bottom,violet,1.4,[5,4]);
    }
    const marks=guides() ? [d.origin,d.ground,d.late][k] : {};
    const early=k===2 && guides() && event && span<=100 && d.early[event];
    if(early && early>=lo && early<=hi) {
      const x=X(early);
      line(x,top,x,bottom,"#9ca2a9",.8,[2,3]);
      text(clamp(x, left+18, right-18),14,event+" early",event==="B"?violet:ink,"center",true);
    }
    // Leave room between nearby letters on narrow screens. Only their
    // labels move. Lines and symbols stay at their timing guides.
    const labels=Object.entries(marks).filter(([,t])=>t>=lo && t<=hi)
      .sort((a,b)=>a[1]-b[1]).map(([name,t])=>({name,x:X(t),label:X(t)}));
    for(let start=0;start<labels.length;){
      let stop=start;
      while(stop+1<labels.length && labels[stop+1].x-labels[stop].x<17)stop++;
      const span=17*(stop-start);
      const x=clamp((labels[start].x+labels[stop].x-span)/2,left,right-span);
      for(let i=start;i<=stop;i++)labels[i].label=x+17*(i-start);
      start=stop+1;
    }
    for(const {name,x,label} of labels) {
      const prime=name==="B′", color=prime?amber:name==="B"?violet:ink;
      const end=k?top:bottom;
      const y=k?14:15;
      if(!k && event===name) {
        ctx.fillStyle="rgba(37,40,44,.12)";
        ctx.beginPath();ctx.arc(x,end,8,0,Math.PI*2);ctx.fill();
      }
      if(k || Math.abs(label-x)>1)line(label,y+3,x,end-3,color,.8);
      if(k && prime)line(x,top,x,bottom,color,1,[3,3]);
      if(k && !prime && event===name)line(x,top,x,bottom,"#9ca2a9",.8,[2,3]);
      if(!k||prime){
        ctx.save();ctx.translate(x,end);
        ctx.fillStyle=color;
        if(prime){
          ctx.rotate(Math.PI/4);ctx.fillRect(-3.6,-3.6,7.2,7.2);ctx.fillStyle="white";ctx.fillRect(-2,-2,4,4);
        }else{
          ctx.beginPath();ctx.arc(0,0,3.6,0,2*Math.PI);ctx.fill();
        }
        ctx.restore();
      }
      text(label,y,early && event===name ? name+" late" : name,color,"center",true);
    }
    if(cursor!==null && (k || !event)) {
      const x=X(cursor+offset);
      if(drag!==null) {
        ctx.fillStyle="rgba(34,88,130,.13)";
        ctx.fillRect(X(drag+offset),top,x-X(drag+offset),bottom-top);
      }
      line(x,top,x,bottom,ink,1,[2,2]);
    }
  }

  function reading(s,time,unit) {
    const i=nearest(s,time), t=s.start+i/s.hz;
    return cursorClock(t)+" · "+(s.raw?String(s.data[i]):number(s.data[i]))+" "+unit;
  }
  function draw(){
    pending=false;
    const delay=shift();
    render(panels[0],0,event?first:lo,event?last:hi);
    render(panels[1],1,lo,hi);
    render(panels[2],2,lo+delay,hi+delay,delay);
    $("groundValue").textContent=cursor===null?"":reading(seismic(),cursor,"counts");
    $("airValue").textContent=cursor===null?"":reading(pressure(),cursor+delay,pressure().raw?"counts":"Pa");
  }
  function schedule(){
    if(document.hidden){draw();return;}
    if(!pending){pending=true;requestAnimationFrame(draw);}
  }
  function update(start=lo,span=hi-lo) {
    span=clamp(span,minimum,end()-first);
    lo=clamp(start,first,end()-span);
    hi=lo+span;cursor=drag=null;
    $("range").textContent=event
      ? "Aligned by timing guides · "+Number(span.toFixed(2))+" s per trace"+(event==="B′" && !guides()?" · Pressure arrival predicted":"")
      : "Shared clock · "+clock(lo)+" – "+clock(hi)+" CET";
    $("prev").disabled=lo<=first;
    $("next").disabled=hi>=end();
    $("minus").disabled=span>=end()-first;
    $("plus").disabled=span<=minimum;
    $("reset").setAttribute("aria-pressed",String(!event && span===d.duration));
    for(const b of events)b.setAttribute("aria-pressed",String(b.dataset.event===event));
    $("rms").checked=ground.value==="divsRms" && source.value==="izhRms" && !band.value;
    band.hidden=!!pressure().raw;
    $("airNote").textContent=pressure().raw ? "BDF · Counts · 20 Hz · Unfiltered" :
      pressure().hz===1 ? "Pa · Median of four sensors · 1 s RMS" : "Pa · Four-sensor beam · 20 Hz";
    $("charts").classList.toggle("noGuides",!guides());
    $("origin").style.cursor=event?"default":"crosshair";
    const visible=t=>lo<=t && t<=hi;
    $("originKey").hidden=!visible(d.origin.B) && !visible(d.origin.B-shift());
    $("primeKey").hidden=!visible(d.late["B′"]-shift());
    $("triangleKey").hidden=ground.value!=="divsRms" || !Object.values(d.possible).some(visible);
    $("groundNote").textContent=seismic().raw?"DIVS · Counts · 40 Hz · Unfiltered":
      seismic().hz===1?"DIVS · Counts · 1 s RMS":"DIVS · Counts · 40 Hz · Filtered";
    draw();
  }
  function zoom(factor) {
    const size=clamp((hi-lo)*factor,minimum,end()-first);
    update((hi+lo-size)/2,size);
  }
  $("prev").onclick=()=>update(lo-(hi-lo)/2);
  $("next").onclick=()=>update(lo+(hi-lo)/2);
  $("minus").onclick=()=>zoom(2);
  $("plus").onclick=()=>zoom(.5);
  $("reset").onclick=()=>{event=null;update(first,d.duration);};
  for(const button of events){
    const name=button.dataset.event;
    button.title="Compare 70 seconds around the seismic and late pressure guides for "+name;
    button.onclick=()=>{event=name;update(d.ground[name]-45,70);};
  }
  $("rms").onchange=()=>{
    if($("rms").checked) {
      previous=[ground.value,source.value,band.value];
      [ground.value,source.value,band.value]=["divsRms","izhRms",""];
    } else {
      [ground.value,source.value,band.value]=previous;
    }
    update();
  };
  ground.onchange=source.onchange=band.onchange=()=>update();
  $("guides").onchange=()=>update();
  $("charts").addEventListener("keydown",e=>{
    if(e.target!==$("charts")||e.ctrlKey||e.metaKey||e.altKey)return;
    const key={"+":"plus","=":"plus","-":"minus","0":"reset",ArrowLeft:"prev",ArrowRight:"next"}[e.key];
    if(key){e.preventDefault();$(key).click();}
  });
  for(const c of panels){
    const time=e=>c.seconds(e.clientX-c.getBoundingClientRect().left);
    c.onpointerdown=e=>{
      if(!e.isPrimary||e.button!==0||(event && c===panels[0]))return;
      c.setPointerCapture(e.pointerId);cursor=drag=time(e);schedule();
    };
    c.onpointermove=e=>{if(e.isPrimary && (!event || c!==panels[0])){cursor=time(e);schedule();}};
    c.onpointerup=e=>{
      if(drag===null||!e.isPrimary)return;
      const stop=time(e),start=drag; drag=null;cursor=stop;
      if(Math.abs(stop-start)>.012*(hi-lo)) {
        const size=Math.max(Math.abs(stop-start),minimum);
        update((stop+start-size)/2,size);
      }else schedule();
    };
    c.onpointercancel=()=>{drag=cursor=null;schedule();};
    c.onpointerleave=e=>{if(drag===null&&e.pointerType==="mouse"){cursor=null;schedule();}};
  }
  window.addEventListener("resize",schedule);
  if (location.hash === "#divcibare") {
    // Show C's ground wave and the later airwave from B in the same window.
    event="B";
    lo=d.ground.B-30;
    hi=lo+240;
    $("rms").click();
  } else update();
})();
