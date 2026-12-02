export function switchTab(event, tabName) {
    document.querySelectorAll('.tab-content').forEach((element) => element.classList.remove('active'));
    document.querySelectorAll('.tab-btn').forEach((element) => element.classList.remove('active'));
    document.getElementById(`tab-${tabName}`)?.classList.add('active');
    event?.currentTarget?.classList.add('active');
}
