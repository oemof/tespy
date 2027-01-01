function removeAnnouncementBanner() {
  var banner = document.getElementsByClassName("announcement")
  banner[0].remove()
};


window.addEventListener('load', async () => {
  const elmnt = document.querySelector('div[oemof-announcement]')
  const response = await fetch(elmnt.getAttribute('oemof-announcement'))
  if (response.status === 200) {
    elmnt.innerHTML = (
      await response.text()
    )
    if (elmnt.innerHTML.length === 0) {
      removeAnnouncementBanner()
    }
  } else if (response.status === 404) {
    removeAnnouncementBanner()
  }
})

document.addEventListener("DOMContentLoaded", () => {
  document.querySelectorAll(".accordion-group").forEach(group => {
    const details = group.querySelectorAll("details");

    details.forEach(d => {
      d.addEventListener("toggle", () => {
        if (d.open) {
          // Close all others inside this group
          details.forEach(other => {
            if (other !== d) {
              other.open = false;
            }
          });
        }
      });
    });
  });
});

// Plotly figures of a fixed size are scaled to the text column as a whole,
// like the SVG figures of matplotlib, so that legend, logo and text keep
// their places
function scalePlotlyFigures() {
  document.querySelectorAll(".plotly-graph-div").forEach(plot => {
    // the version of Plotly decides which of the two carries the size
    const figure = [plot, plot.parentElement].find(
      e => e.style.width.endsWith("px") && e.style.height.endsWith("px")
    );
    if (!figure) {
      return;
    }
    const width = parseFloat(figure.style.width);
    const height = parseFloat(figure.style.height);
    let holder = figure.parentElement;
    if (!holder.classList.contains("plotly-scaled")) {
      holder = document.createElement("div");
      holder.className = "plotly-scaled";
      figure.replaceWith(holder);
      holder.appendChild(figure);
      figure.style.transformOrigin = "0 0";
    }
    const factor = holder.clientWidth / width;
    figure.style.transform = `scale(${factor})`;
    holder.style.height = `${height * factor}px`;
  });
}

document.addEventListener("DOMContentLoaded", () => {
  scalePlotlyFigures();
  window.addEventListener("resize", scalePlotlyFigures);
});
